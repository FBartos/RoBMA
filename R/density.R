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

.ordered_unit_shares <- function(draws, unit) {
  if (!is.null(unit$fixed)) {
    return(matrix(unit$fixed, nrow(draws), length(unit$ids), byrow = TRUE))
  }
  if (!is.null(unit$logits) && all(unit$logits %in% colnames(draws))) {
    L <- draws[, unit$logits, drop = FALSE]
    k <- length(unit$ids)
    n <- nrow(draws)
    log_s <- matrix(0, n, k)
    cum_rem <- numeric(n)
    for (j in seq_len(k - 1L)) {
      log_s[, j] <- cum_rem + stats::plogis(L[, j], log.p = TRUE)
      cum_rem <- cum_rem + stats::plogis(-L[, j], log.p = TRUE)
    }
    log_s[, k] <- cum_rem
    return(exp(log_s))
  }
  draws[, unit$shares, drop = FALSE]
}

.ordered_unit_proj <- function(draws, unit, c_vec) {
  n <- nrow(draws)
  if (!is.null(unit$logits) && all(unit$logits %in% colnames(draws))) {
    L <- draws[, unit$logits, drop = FALSE]
    k <- length(unit$ids)
    log_s <- matrix(0, n, k)
    cum_rem <- numeric(n)
    for (j in seq_len(k - 1L)) {
      log_s[, j] <- cum_rem + stats::plogis(L[, j], log.p = TRUE)
      cum_rem <- cum_rem + stats::plogis(-L[, j], log.p = TRUE)
    }
    log_s[, k] <- cum_rem
    nz <- which(c_vec != 0)
    if (length(nz) && (all(c_vec[nz] > 0) || all(c_vec[nz] < 0))) {
      sgn <- if (c_vec[nz[1L]] > 0) 1 else -1
      terms <- sweep(log_s[, nz, drop = FALSE], 2L, log(abs(c_vec[nz])), "+")
      mx <- apply(terms, 1L, max)
      log_abs <- mx + log(rowSums(exp(terms - mx)))
      return(list(s = sgn * exp(log_abs), log_abs_s = log_abs, shares = exp(log_s), log_shares = log_s))
    }
    sh <- exp(log_s)
    s <- as.numeric(sh %*% c_vec)
    return(list(s = s, log_abs_s = ifelse(s != 0, log(abs(s)), -Inf), shares = sh, log_shares = log_s))
  }
  sh <- .ordered_unit_shares(draws, unit)
  s <- as.numeric(sh %*% c_vec)
  list(s = s, log_abs_s = ifelse(s != 0, log(abs(s)), -Inf), shares = sh, log_shares = NULL)
}

.density_gl_rule <- function(n) {
  j <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  J[cbind(j, j + 1L)] <- j / sqrt(4 * j^2 - 1)
  eig <- eigen(J + t(J), symmetric = TRUE)
  ord <- order(eig$values)
  list(x = 0.5 * (eig$values[ord] + 1), w = eig$vectors[1L, ord]^2)
}

.density_beta_nodes <- function(A, B, n_gl = 24L, extra = numeric(0),
                                probs = c(1e-3, 1e-2, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1 - 1e-3),
                                compact = FALSE) {
  qs <- if (min(A, B) >= 0.02) suppressWarnings(stats::qbeta(probs, A, B)) else numeric(0)
  ex <- extra[is.finite(extra) & extra > 0 & extra < 1]
  rule <- .density_gl_rule(n_gl)
  log_norm <- -lbeta(A, B)
  run_half <- function(h_lo, h_hi, side) {
    if (side == "left" && A < 1) {
      base_k <- if (compact) numeric(0) else c(1e-6, 1e-3, 1e-2, 0.05, 0.15, 0.3)
      u_pts <- c(h_lo, h_hi, base_k,
                 qs[is.finite(qs) & qs >= h_lo & qs <= h_hi],
                 ex[ex > h_lo & ex < h_hi])
      s_hi <- h_hi^A
      s_fracs <- if (compact) c(0.5, 1) else c(0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1)
      s_pts <- sort(unique(c(0, s_hi * s_fracs, u_pts^A)))
      s_pts <- s_pts[is.finite(s_pts) & s_pts >= 0 & s_pts <= s_hi]
      s_pts <- s_pts[c(TRUE, diff(s_pts) > 1e-12 * max(1, s_hi))]
      if (s_pts[length(s_pts)] < s_hi) s_pts[length(s_pts)] <- s_hi
      u_l <- w_l <- vector("list", length(s_pts) - 1L)
      for (p in seq_len(length(s_pts) - 1L)) {
        sa <- s_pts[p]; sb <- s_pts[p + 1L]
        u <- (sa + (sb - sa) * rule$x)^(1 / A)
        u_l[[p]] <- u
        w_l[[p]] <- (sb - sa) * rule$w * exp(log_norm - log(A) + (B - 1) * log1p(-u))
      }
    } else if (side == "right" && B < 1) {
      base_k <- if (compact) numeric(0) else 1 - c(1e-6, 1e-3, 1e-2, 0.05, 0.15, 0.3)
      u_pts <- c(h_lo, h_hi, base_k,
                 qs[is.finite(qs) & qs >= h_lo & qs <= h_hi],
                 ex[ex > h_lo & ex < h_hi])
      s_hi <- (1 - h_lo)^B
      s_fracs <- if (compact) c(0.5, 1) else c(0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1)
      s_pts <- sort(unique(c(0, s_hi * s_fracs, (1 - u_pts)^B)))
      s_pts <- s_pts[is.finite(s_pts) & s_pts >= 0 & s_pts <= s_hi]
      s_pts <- s_pts[c(TRUE, diff(s_pts) > 1e-12 * max(1, s_hi))]
      if (s_pts[length(s_pts)] < s_hi) s_pts[length(s_pts)] <- s_hi
      u_l <- w_l <- vector("list", length(s_pts) - 1L)
      for (p in seq_len(length(s_pts) - 1L)) {
        sa <- s_pts[p]; sb <- s_pts[p + 1L]
        u <- 1 - (sa + (sb - sa) * rule$x)^(1 / B)
        u_l[[p]] <- u
        w_l[[p]] <- (sb - sa) * rule$w * exp(log_norm - log(B) + (A - 1) * log(u))
      }
    } else {
      u_pts <- sort(unique(c(h_lo, h_hi, qs[is.finite(qs) & qs >= h_lo & qs <= h_hi],
                             ex[ex > h_lo & ex < h_hi])))
      u_pts <- u_pts[c(TRUE, diff(u_pts) > 1e-12)]
      if (u_pts[length(u_pts)] < h_hi) u_pts[length(u_pts)] <- h_hi
      u_l <- w_l <- vector("list", length(u_pts) - 1L)
      for (p in seq_len(length(u_pts) - 1L)) {
        a0 <- u_pts[p]; b0 <- u_pts[p + 1L]
        u <- a0 + (b0 - a0) * rule$x
        u_l[[p]] <- u
        w_l[[p]] <- (b0 - a0) * rule$w * exp(log_norm + (A - 1) * log(u) + (B - 1) * log1p(-u))
      }
    }
    list(u = unlist(u_l, use.names = FALSE), w = unlist(w_l, use.names = FALSE))
  }
  l <- run_half(0, 0.5, "left")
  r <- run_half(0.5, 1, "right")
  u <- c(l$u, r$u); w <- c(l$w, r$w)
  ok <- is.finite(u) & is.finite(w) & u >= 0 & u <= 1 & w > 0
  w_ok <- w[ok]
  list(u = u[ok], w = w_ok, mass_error = abs(sum(w_ok) - 1))
}

# Resolve per-row active component law for coordinate `id` (scalar or ordered total)
# on draw indices `rows`, honoring both `a$fit$events` and `a$fit$choices`.
.coordinate_row_laws <- function(a, rows, id, group, law_on, law_off = NULL) {
  n <- length(rows)
  ev <- a$fit$events[rows, group]
  moving <- rep(FALSE, n)
  law_key <- integer(n)
  law_table <- list()
  for (state in c(TRUE, FALSE)) {
    sel <- ev == state
    if (!any(sel)) next
    law <- if (state) law_on else law_off
    if (is.null(law)) next
    indicator <- a$fit$choices[[id]][[if (state) "on" else "off"]]
    components <- if (inherits(law, "bt_mixture")) law$laws else list(law)
    for (k in seq_along(components)) {
      comp <- components[[k]]
      use <- if (length(indicator)) sel & (indicator[rows] == k) else sel
      if (!any(use)) next
      idx <- length(law_table) + 1L
      law_table[[idx]] <- comp
      law_key[use] <- idx
      if (!identical(comp$distribution, "point")) moving[use] <- TRUE
    }
  }
  list(moving = moving, law_key = law_key, laws = law_table)
}

# Exact Shewchuk expansion inner product matching BayesTools' exact inner product,
# ensuring prior and posterior select identical support branches on binary64 inputs.
.density_exact_sum_prods <- function(ws, xs) {
  split_c <- 134217729
  grow <- function(exp_vec, b) {
    if (b == 0) return(exp_vec)
    n_e <- length(exp_vec)
    if (n_e == 0L) return(b)
    q <- b
    out <- numeric(n_e + 1L)
    k <- 0L
    for (i in seq_len(n_e)) {
      a <- exp_vec[i]
      s <- q + a
      bv <- s - q
      err <- (q - (s - bv)) + (a - bv)
      if (!is.finite(err)) err <- 0
      if (err != 0) {
        k <- k + 1L
        out[k] <- err
      }
      q <- s
    }
    if (q != 0 || k == 0L) {
      k <- k + 1L
      out[k] <- q
    }
    out[seq_len(k)]
  }
  e <- numeric(0)
  for (i in seq_along(ws)) {
    wi <- unname(ws[i])
    xi <- unname(xs[i])
    if (wi == 0 || xi == 0) next
    p <- wi * xi
    cw <- split_c * wi
    wh <- cw - (cw - wi)
    wl <- wi - wh
    cx <- split_c * xi
    xh <- cx - (cx - xi)
    xl <- xi - xh
    ep <- ((wh * xh - p) + wh * xl + wl * xh) + wl * xl
    if (!is.finite(ep)) ep <- 0
    e <- grow(e, ep)
    e <- grow(e, p)
  }
  if (!length(e)) return(0)
  if (length(e) > 1L) {
    q <- e[length(e)]
    top <- numeric(length(e))
    b_idx <- length(e)
    for (i in seq.int(length(e) - 1L, 1L, by = -1L)) {
      s <- q + e[i]
      bv <- s - q
      err <- (q - (s - bv)) + (e[i] - bv)
      if (!is.finite(err)) err <- 0
      if (err != 0) {
        top[b_idx] <- s
        b_idx <- b_idx - 1L
        q <- err
      } else {
        q <- s
      }
    }
    top[b_idx] <- q
    e2 <- top[b_idx:length(e)]
    k <- 0L
    out <- numeric(length(e2))
    q <- e2[1L]
    if (length(e2) > 1L) {
      for (i in 2L:length(e2)) {
        s <- q + e2[i]
        bv <- s - q
        err <- (q - (s - bv)) + (e2[i] - bv)
        if (!is.finite(err)) err <- 0
        if (err != 0) {
          k <- k + 1L
          out[k] <- err
        }
        q <- s
      }
    }
    k <- k + 1L
    out[k] <- q
    e <- out[seq_len(k)]
  }
  e[length(e)]
}

.exact_offset_residual <- function(sc_w, sc_x, at_val) {
  if (!length(sc_w)) return(at_val)
  -.density_exact_sum_prods(c(unname(sc_w), -1), c(unname(sc_x), at_val))
}

.exact_endpoint_residual <- function(sc_w, sc_x, s_end, t_end, at_val) {
  -.density_exact_sum_prods(c(unname(sc_w), s_end, -1), c(unname(sc_x), t_end, at_val))
}

# Group rows by exact deterministic scalar coordinate realizations so each
# deterministic-offset branch evaluates identical compensated binary64 residuals.
.group_deterministic_scalars <- function(sc_mat) {
  n <- nrow(sc_mat)
  if (n <= 1L || ncol(sc_mat) == 0L) return(rep(1L, n))
  same_all <- TRUE
  for (j in seq_len(ncol(sc_mat))) {
    if (any(sc_mat[, j] != sc_mat[1L, j])) {
      same_all <- FALSE
      break
    }
  }
  if (same_all) return(rep(1L, n))
  keys <- vapply(seq_len(n), function(ii) digest::digest(as.numeric(sc_mat[ii, ]), algo = "xxhash64"), "")
  match(keys, unique(keys))
}

# Collect all 2-value ordered product support extreme corners (t_end, u_end)
# with finite/infinite endpoint density asymptotics for Y = T * (c0 + (c1 - c0) * U).
.ordered_2val_endpoint_corners <- function(vals, alpha, c_vec, law_T) {
  c0 <- vals[1L]; c1 <- vals[2L]; span <- c1 - c0
  I1 <- which(c_vec == c1); I0 <- which(c_vec == c0)
  A <- sum(alpha[I1]); B <- sum(alpha[I0])
  t_lo <- law_T$lower; t_hi <- law_T$upper
  prod_b <- function(t_b, s_b) if (t_b == 0 || s_b == 0) 0 else t_b * s_b
  cp <- c(prod_b(t_lo, c0), prod_b(t_lo, c1), prod_b(t_hi, c0), prod_b(t_hi, c1))
  y_min <- min(cp); y_max <- max(cp)
  as_lo <- if (is.finite(t_lo)) .ordered_law_end_asymp(law_T, "lower") else NULL
  as_hi <- if (is.finite(t_hi)) .ordered_law_end_asymp(law_T, "upper") else NULL
  raw_c <- list(
    list(t_end = t_lo, as_t = as_lo, u_end = 0, s_end = c0, p_u = A),
    list(t_end = t_lo, as_t = as_lo, u_end = 1, s_end = c1, p_u = B),
    list(t_end = t_hi, as_t = as_hi, u_end = 0, s_end = c0, p_u = A),
    list(t_end = t_hi, as_t = as_hi, u_end = 1, s_end = c1, p_u = B)
  )
  out <- list()
  for (cs in raw_c) {
    if (!is.finite(cs$t_end) || cs$t_end == 0 || cs$s_end == 0) next
    yv <- cs$t_end * cs$s_end
    is_ext <- (is.finite(y_max) && abs(yv - y_max) <= 1e-14 * max(1, abs(y_max))) ||
      (is.finite(y_min) && abs(yv - y_min) <= 1e-14 * max(1, abs(y_min)))
    if (!is_ext || is.null(cs$as_t) || !is.finite(cs$as_t$order)) next
    q_t <- cs$as_t$order
    p_u <- cs$p_u
    if (p_u + q_t <= 1 + 1e-12) {
      log_f <- if (abs(p_u + q_t - 1) <= 1e-12 && is.finite(cs$as_t$log_c)) {
        cs$as_t$log_c + lbeta(p_u, q_t) - lbeta(A, B) -
          q_t * log(abs(cs$s_end)) - p_u * log(abs(cs$t_end) * span)
      } else Inf
      out[[length(out) + 1L]] <- list(
        t_end = cs$t_end, u_end = cs$u_end, s_end = cs$s_end,
        p_u = p_u, q_t = q_t, log_f_end = log_f, inf = (p_u + q_t < 1 - 1e-12)
      )
    }
  }
  out
}

# Collect all 3-value ordered product extreme outer corners (t_end, v_end)
# with finite/infinite endpoint density asymptotics for Y = T * S.
.ordered_3val_endpoint_corners <- function(vals, alpha, c_vec, law_T) {
  v1 <- vals[1L]; v2 <- vals[2L]; v3 <- vals[3L]
  A1 <- sum(alpha[c_vec == v1]); A2 <- sum(alpha[c_vec == v2]); A3 <- sum(alpha[c_vec == v3])
  t_lo <- law_T$lower; t_hi <- law_T$upper
  prod_b <- function(t_b, s_b) if (t_b == 0 || s_b == 0) 0 else t_b * s_b
  cp <- c(prod_b(t_lo, v1), prod_b(t_lo, v3), prod_b(t_hi, v1), prod_b(t_hi, v3))
  y_min <- min(cp); y_max <- max(cp)
  as_lo <- if (is.finite(t_lo)) .ordered_law_end_asymp(law_T, "lower") else NULL
  as_hi <- if (is.finite(t_hi)) .ordered_law_end_asymp(law_T, "upper") else NULL
  raw_c <- list(
    list(t_end = t_lo, as_t = as_lo, s_end = v1, is_hi = FALSE, A_end = A1, p_u = A2 + A3, A_other = A3),
    list(t_end = t_lo, as_t = as_lo, s_end = v3, is_hi = TRUE,  A_end = A3, p_u = A1 + A2, A_other = A1),
    list(t_end = t_hi, as_t = as_hi, s_end = v1, is_hi = FALSE, A_end = A1, p_u = A2 + A3, A_other = A3),
    list(t_end = t_hi, as_t = as_hi, s_end = v3, is_hi = TRUE,  A_end = A3, p_u = A1 + A2, A_other = A1)
  )
  out <- list()
  for (cs in raw_c) {
    if (!is.finite(cs$t_end) || cs$t_end == 0 || cs$s_end == 0) next
    yv <- cs$t_end * cs$s_end
    is_ext <- (is.finite(y_max) && abs(yv - y_max) <= 1e-14 * max(1, abs(y_max))) ||
      (is.finite(y_min) && abs(yv - y_min) <= 1e-14 * max(1, abs(y_min)))
    if (!is_ext || is.null(cs$as_t) || !is.finite(cs$as_t$order)) next
    q_t <- cs$as_t$order; p_u <- cs$p_u
    if (p_u + q_t <= 1 + 1e-12) {
      log_f <- if (abs(p_u + q_t - 1) <= 1e-12 && is.finite(cs$as_t$log_c)) {
        nz <- .density_beta_nodes(A2, cs$A_other, n_gl = 32L)
        h_z <- if (cs$is_hi) (v3 - v1) - (v2 - v1) * nz$u else (v3 - v1) - (v3 - v2) * nz$u
        cs$as_t$log_c + lbeta(p_u, q_t) - lbeta(cs$A_end, p_u) -
          q_t * log(abs(cs$s_end)) - p_u * log(abs(cs$t_end)) +
          log(sum(nz$w * h_z^(-p_u)))
      } else Inf
      out[[length(out) + 1L]] <- list(
        t_end = cs$t_end, s_end = cs$s_end, is_hi = cs$is_hi,
        p_u = p_u, q_t = q_t, log_f_end = log_f, inf = (p_u + q_t < 1 - 1e-12)
      )
    }
  }
  out
}

# Build exact 1D quadrature nodes (t, u, log_w) for the conditional numerator
# int_{c0 < y/t < c1} f_T(t) * f_U((y/t - c0)/(c1 - c0)) / (|t| * (c1 - c0)) * L(t, u(t)) dt
# handling arbitrarily small near-zero targets (e.g. y = 1e-17) and singular endpoints.
.ordered_2val_target_t_nodes <- function(law_T, y_target, c0, c1, A, B, n_gl = 24L, extra_t = numeric(0)) {
  if (!is.finite(y_target) || y_target == 0) {
    return(list(t = numeric(0), u = numeric(0), log_w = numeric(0)))
  }
  span <- c1 - c0
  t_lo <- law_T$lower; t_hi <- law_T$upper
  ivs <- list()
  if (y_target > 0) {
    if (c1 > 0 && t_hi > 0) {
      ta <- max(t_lo, y_target / c1)
      tb <- if (c0 > 0) min(t_hi, y_target / c0) else t_hi
      if (tb > ta) ivs[[length(ivs) + 1L]] <- c(ta, tb)
    }
    if (c0 < 0 && t_lo < 0) {
      ta <- if (c1 < 0) max(t_lo, y_target / c1) else t_lo
      tb <- min(t_hi, y_target / c0)
      if (tb > ta) ivs[[length(ivs) + 1L]] <- c(ta, tb)
    }
  } else {
    if (c0 < 0 && t_hi > 0) {
      ta <- max(t_lo, y_target / c0)
      tb <- if (c1 < 0) min(t_hi, y_target / c1) else t_hi
      if (tb > ta) ivs[[length(ivs) + 1L]] <- c(ta, tb)
    }
    if (c1 > 0 && t_lo < 0) {
      ta <- if (c0 > 0) max(t_lo, y_target / c0) else t_lo
      tb <- min(t_hi, y_target / c1)
      if (tb > ta) ivs[[length(ivs) + 1L]] <- c(ta, tb)
    }
  }
  if (!length(ivs)) return(list(t = numeric(0), u = numeric(0), log_w = numeric(0)))
  rule <- .density_gl_rule(n_gl)
  as_lo <- if (is.finite(t_lo)) .ordered_law_end_asymp(law_T, "lower") else NULL
  as_hi <- if (is.finite(t_hi)) .ordered_law_end_asymp(law_T, "upper") else NULL
  t_qs <- BayesTools::bt_quantile(law_T, c(1e-4, 1e-2, 0.05, 0.15, 0.35, 0.5, 0.65, 0.85, 0.95, 0.99, 1 - 1e-4))
  u_qs <- if (min(A, B) >= 0.02) suppressWarnings(stats::qbeta(c(1e-3, 1e-2, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99, 1 - 1e-3), A, B)) else numeric(0)
  t_from_u <- if (length(u_qs)) y_target / (c0 + span * u_qs) else numeric(0)
  t_all_k <- c(t_qs, t_from_u, extra_t)
  t_all_k <- t_all_k[is.finite(t_all_k)]

  t_l <- u_l <- lw_l <- list()
  lb_ab <- lbeta(A, B)
  eval_u_beta <- function(tv) {
    q_v <- y_target / tv
    u_raw <- (q_v - c0) / span
    om_u <- (c1 - q_v) / span
    ok <- is.finite(u_raw) & is.finite(om_u) & u_raw > 0 & om_u > 0 & tv != 0
    if (!any(ok)) return(list(ok = ok, uv = numeric(0), log_du = numeric(0)))
    ur <- u_raw[ok]; om <- om_u[ok]
    log_u <- ifelse(om < 0.5, log1p(-om), log(ur))
    log_om <- ifelse(ur < 0.5, log1p(-ur), log(om))
    log_du <- -lb_ab + (A - 1) * log_u + (B - 1) * log_om
    uv <- pmin(1, pmax(0, ifelse(om < 0.5, 1 - om, ur)))
    list(ok = ok, uv = uv, log_du = log_du)
  }

  for (iv in ivs) {
    ta <- iv[1L]; tb <- iv[2L]
    inner_k <- t_all_k[t_all_k > ta & t_all_k < tb]
    cap_a <- if (is.finite(ta)) ta else if (length(inner_k)) min(inner_k) else tb - 1
    cap_b <- if (is.finite(tb)) tb else if (length(inner_k)) max(inner_k) else ta + 1
    # Geometric decade knots on the finite integration range [cap_a, cap_b], including
    # unbounded totals (e.g. Gamma) after resolving cap_a/cap_b.
    g_k <- numeric(0)
    if (is.finite(cap_a) && is.finite(cap_b) && cap_a > 0 && cap_b / cap_a > 10) {
      g_k <- 10^seq(log10(cap_a) + 0.5, log10(cap_b) - 0.25, by = 0.5)
    } else if (is.finite(cap_a) && is.finite(cap_b) && cap_b < 0 && cap_a / cap_b > 10) {
      g_k <- -10^seq(log10(-cap_b) + 0.5, log10(-cap_a) - 0.25, by = 0.5)
    }
    pts <- sort(unique(c(cap_a, inner_k, g_k, cap_b)))
    pts <- pts[is.finite(pts) & pts >= cap_a & pts <= cap_b]
    p_sc <- pmin(pmax(abs(pts[-1L]), abs(pts[-length(pts)]), .Machine$double.xmin),
                 max(cap_b - cap_a, .Machine$double.xmin))
    pts <- pts[c(TRUE, diff(pts) > 1e-13 * p_sc)]
    if (length(pts) < 2L) pts <- c(cap_a, cap_b)
    if (pts[length(pts)] < cap_b) pts[length(pts)] <- cap_b

    # Determine endpoint singularity details at cap_a and cap_b (exact t-bound match only).
    end_info <- function(t_end, is_left) {
      hit_t <- FALSE; q_t <- 1; as_t <- NULL
      if (is_left && is.finite(t_lo) && t_end == t_lo && !is.null(as_lo) && is.finite(as_lo$order)) {
        hit_t <- TRUE; q_t <- as_lo$order; as_t <- as_lo
      } else if (!is_left && is.finite(t_hi) && t_end == t_hi && !is.null(as_hi) && is.finite(as_hi$order)) {
        hit_t <- TRUE; q_t <- as_hi$order; as_t <- as_hi
      }
      hit_u0 <- c0 != 0 && abs(t_end - y_target / c0) <= 1e-12 * max(1, abs(t_end))
      hit_u1 <- c1 != 0 && abs(t_end - y_target / c1) <= 1e-12 * max(1, abs(t_end))
      p_u <- if (hit_u0) A else if (hit_u1) B else 1
      list(pow = p_u + q_t - 1, q_t = q_t, hit_t = hit_t, as_t = as_t,
           hit_u0 = hit_u0, hit_u1 = hit_u1, p_u = p_u)
    }
    pa_info <- if (is.finite(ta) && cap_a == ta) end_info(ta, TRUE) else list(pow = 1)
    pb_info <- if (is.finite(tb) && cap_b == tb) end_info(tb, FALSE) else list(pow = 1)
    warp_lo <- pa_info$pow > 1e-12 && pa_info$pow < 1 - 1e-12
    warp_hi <- pb_info$pow > 1e-12 && pb_info$pow < 1 - 1e-12

    eval_warped_zone <- function(t_end, t_lim, sgn_t, info) {
      del <- abs(t_lim - t_end)
      if (!(del > 0)) return(invisible(NULL))
      pow <- info$pow
      inner_z <- pts[pts > min(t_end, t_lim) & pts < max(t_end, t_lim)]
      z_sub <- if (length(inner_z)) (abs(inner_z - t_end) / del)^pow else numeric(0)
      z_pts <- sort(unique(c(0, 1e-3, 1e-2, 0.05, 0.2, 0.5, z_sub[is.finite(z_sub) & z_sub > 0 & z_sub < 1], 1)))
      z_pts <- z_pts[c(TRUE, diff(z_pts) > 1e-13 * pmax(z_pts[-1L], .Machine$double.xmin))]
      if (z_pts[length(z_pts)] < 1) z_pts[length(z_pts)] <- 1
      u_e <- pmin(1, pmax(0, if (t_end != 0) (y_target / t_end - c0) / span else 0))
      log_c_t <- if (isTRUE(info$hit_t) && !is.null(info$as_t) && is.finite(info$as_t$log_c)) {
        info$as_t$log_c
      } else {
        BayesTools::bt_log_density(law_T, t_end)
      }
      log_c_u <- if (isTRUE(info$hit_u0) && t_end != 0) {
        -lb_ab + (A - 1) * (log(abs(y_target)) - 2 * log(abs(t_end)) - log(span))
      } else if (isTRUE(info$hit_u1) && t_end != 0) {
        -lb_ab + (B - 1) * (log(abs(y_target)) - 2 * log(abs(t_end)) - log(span))
      } else {
        stats::dbeta(u_e, A, B, log = TRUE)
      }
      log_small_const <- if (is.finite(log_c_t) && is.finite(log_c_u) && t_end != 0) {
        log_c_t + log_c_u - log(abs(t_end)) - log(span) + pow * log(del) - log(pow)
      } else -Inf
      for (zp in seq_len(length(z_pts) - 1L)) {
        za <- z_pts[zp]; zb <- z_pts[zp + 1L]
        if (!(zb > za)) next
        zv <- za + (zb - za) * rule$x
        lwz <- log(zb - za) + log(rule$w)
        log_eps <- log(del) + (1 / pow) * log(zv)
        small <- log_eps < log(1e-12 * abs(t_end))
        if (any(small) && is.finite(log_small_const)) {
          n_s <- sum(small)
          t_l[[length(t_l) + 1L]] <<- rep(t_end, n_s)
          u_l[[length(u_l) + 1L]] <<- rep(u_e, n_s)
          lw_l[[length(lw_l) + 1L]] <<- lwz[small] + log_small_const
        }
        if (any(!small)) {
          idx_ns <- which(!small)
          tv <- t_end + sgn_t * exp(log_eps[idx_ns])
          ub <- eval_u_beta(tv)
          if (any(ub$ok)) {
            ok <- ub$ok
            lw <- lwz[idx_ns[ok]] + log(del) - log(pow) + (1 / pow - 1) * log(zv[idx_ns[ok]]) +
              BayesTools::bt_log_density(law_T, tv[ok]) + ub$log_du -
              log(abs(tv[ok])) - log(span)
            ok2 <- is.finite(lw)
            if (any(ok2)) {
              t_l[[length(t_l) + 1L]] <<- tv[ok][ok2]
              u_l[[length(u_l) + 1L]] <<- ub$uv[ok2]
              lw_l[[length(lw_l) + 1L]] <<- lw[ok2]
            }
          }
        }
      }
    }

    if (!is.finite(ta)) {
      sp <- max(1, cap_b - cap_a)
      tv <- cap_a - sp * (1 - rule$x) / rule$x
      ub <- eval_u_beta(tv)
      if (any(ub$ok)) {
        ok <- ub$ok
        lw <- log(rule$w[ok]) + log(sp) - 2 * log(rule$x[ok]) +
          BayesTools::bt_log_density(law_T, tv[ok]) + ub$log_du -
          log(abs(tv[ok])) - log(span)
        ok2 <- is.finite(lw)
        if (any(ok2)) { t_l[[length(t_l) + 1L]] <- tv[ok][ok2]; u_l[[length(u_l) + 1L]] <- ub$uv[ok2]; lw_l[[length(lw_l) + 1L]] <- lw[ok2] }
      }
    }
    span_c <- cap_b - cap_a
    lo_idx <- 1L
    hi_idx <- length(pts)
    if (warp_lo && length(pts) >= 2L) {
      lim_lo <- cap_a + (if (warp_hi) 0.5 else 0.25) * span_c
      cand_lo <- which(pts >= lim_lo)
      lo_idx <- if (length(cand_lo)) min(cand_lo) else length(pts)
      if (warp_hi && lo_idx >= length(pts)) lo_idx <- max(2L, length(pts) - 1L)
      eval_warped_zone(cap_a, pts[lo_idx], 1, pa_info)
    }
    if (warp_hi && length(pts) >= 2L && lo_idx < length(pts)) {
      lim_hi <- if (warp_lo) cap_a + 0.5 * span_c else cap_b - 0.25 * span_c
      cand_hi <- which(pts <= lim_hi)
      hi_idx <- if (length(cand_hi)) max(lo_idx, max(cand_hi)) else lo_idx
      if (hi_idx >= length(pts)) hi_idx <- max(lo_idx, length(pts) - 1L)
    }
    if (hi_idx > lo_idx) {
      for (p in seq.int(lo_idx, hi_idx - 1L)) {
        a0 <- pts[p]; b0 <- pts[p + 1L]
        if (!(b0 > a0)) next
        tv <- a0 + (b0 - a0) * rule$x
        ub <- eval_u_beta(tv)
        if (any(ub$ok)) {
          ok <- ub$ok
          lw <- log(rule$w[ok]) + log(b0 - a0) + BayesTools::bt_log_density(law_T, tv[ok]) +
            ub$log_du - log(abs(tv[ok])) - log(span)
          ok2 <- is.finite(lw)
          if (any(ok2)) { t_l[[length(t_l) + 1L]] <- tv[ok][ok2]; u_l[[length(u_l) + 1L]] <- ub$uv[ok2]; lw_l[[length(lw_l) + 1L]] <- lw[ok2] }
        }
      }
    }
    if (warp_hi && hi_idx < length(pts)) {
      eval_warped_zone(cap_b, pts[hi_idx], -1, pb_info)
    }
    if (!is.finite(tb)) {
      sp <- max(1, cap_b - cap_a)
      tv <- cap_b + sp * (1 - rule$x) / rule$x
      ub <- eval_u_beta(tv)
      if (any(ub$ok)) {
        ok <- ub$ok
        lw <- log(rule$w[ok]) + log(sp) - 2 * log(rule$x[ok]) +
          BayesTools::bt_log_density(law_T, tv[ok]) + ub$log_du -
          log(abs(tv[ok])) - log(span)
        ok2 <- is.finite(lw)
        if (any(ok2)) { t_l[[length(t_l) + 1L]] <- tv[ok][ok2]; u_l[[length(u_l) + 1L]] <- ub$uv[ok2]; lw_l[[length(lw_l) + 1L]] <- lw[ok2] }
      }
    }
  }
  list(t = unlist(t_l, use.names = FALSE), u = unlist(u_l, use.names = FALSE), log_w = unlist(lw_l, use.names = FALSE))
}

.ordered_contrast_info <- function(model, weights) {
  units <- model$structured$units
  if (!length(units)) return(NULL)
  w <- weights
  if (length(model$aliases)) {
    for (id in intersect(names(w), names(model$aliases))) {
      target <- model$aliases[[id]]
      w[target] <- (if (target %in% names(w)) w[[target]] else 0) + w[[id]]
      w <- w[names(w) != id]
    }
  }
  w <- w[w != 0]
  if (!length(w)) return(NULL)
  ord_units <- Filter(function(u) u$law$distribution == "ordered", units)
  if (!length(ord_units)) return(NULL)
  split_counts <- table(vapply(ord_units, function(u) u$split, ""))
  rand_units <- list()
  rand_inc <- character()
  for (u in ord_units) {
    use <- intersect(u$ids, names(w))
    if (!length(use)) next
    if (!is.null(u$fixed)) next
    c_vec <- numeric(length(u$ids))
    c_vec[match(use, u$ids)] <- w[use]
    if (all(c_vec == c_vec[1L])) next
    rand_units[[length(rand_units) + 1L]] <- list(
      unit = u,
      c_vec = c_vec,
      alpha = model$structured$allocations[[u$split]]$alpha,
      shared_split = as.integer(split_counts[[u$split]]) > 1L
    )
    rand_inc <- c(rand_inc, u$ids)
  }
  if (!length(rand_units)) return(NULL)
  scalar_w <- w[!names(w) %in% rand_inc]
  list(rand_units = rand_units, scalar_w = scalar_w)
}

.ordered_law_zero_order <- function(law) {
  if (law$lower > 0 || law$upper < 0) return(Inf)
  if (identical(law$distribution, "moment") && law$parameters$location == 0) {
    return(2 * law$parameters$order + 1)
  }
  if (identical(law$distribution, "gamma") && law$lower == 0) return(law$parameters$shape)
  if (identical(law$distribution, "beta") && law$lower == 0) return(law$parameters$alpha)
  ld0 <- BayesTools::bt_log_density(law, 0)
  if (is.finite(ld0)) return(1)
  if (ld0 == -Inf) return(Inf)
  0.5
}

.ordered_law_zero_regime <- function(law) {
  r <- .ordered_law_zero_order(law)
  if (r > 1 + 1e-12) return("gt1")
  if (abs(r - 1) <= 1e-12) return("eq1")
  "lt1"
}

.ordered_law_zero_log_c <- function(law, r_ord) {
  if (identical(law$distribution, "gamma") && law$lower == 0) {
    r <- law$parameters$shape
    lam <- law$parameters$rate
    lz <- if (is.finite(law$upper)) stats::pgamma(law$upper, r, rate = lam, log.p = TRUE) else 0
    return(r * log(lam) - lgamma(r) - lz)
  }
  if (identical(law$distribution, "beta") && law$lower == 0) {
    a <- law$parameters$alpha; b <- law$parameters$beta
    lz <- if (law$upper < 1) stats::pbeta(law$upper, a, b, log.p = TRUE) else 0
    return(-lbeta(a, b) - lz)
  }
  # Fallback for general laws with 1 < r_ord <= 2.5 via small positive probe.
  t_p <- 1e-12
  ld_p <- BayesTools::bt_log_density(law, if (law$upper > 0) t_p else -t_p)
  if (is.finite(ld_p)) ld_p - (r_ord - 1) * log(t_p) else -Inf
}

.ordered_law_end_asymp <- function(law, side = c("lower", "upper")) {
  side <- match.arg(side)
  end <- if (side == "lower") law$lower else law$upper
  if (!is.finite(end)) return(list(order = Inf, log_c = -Inf))
  if (identical(law$distribution, "beta")) {
    a <- law$parameters$alpha; b <- law$parameters$beta
    mass <- stats::pbeta(law$upper, a, b) - stats::pbeta(law$lower, a, b)
    log_z <- if (mass > 0) log(mass) else 0
    if (side == "lower" && law$lower == 0) return(list(order = a, log_c = -lbeta(a, b) - log_z))
    if (side == "upper" && law$upper == 1) return(list(order = b, log_c = -lbeta(a, b) - log_z))
  }
  if (identical(law$distribution, "gamma") && side == "lower" && law$lower == 0) {
    r <- law$parameters$shape; lam <- law$parameters$rate
    lz <- if (is.finite(law$upper)) stats::pgamma(law$upper, r, rate = lam, log.p = TRUE) else 0
    return(list(order = r, log_c = r * log(lam) - lgamma(r) - lz))
  }
  ld <- BayesTools::bt_log_density(law, end)
  list(order = 1, log_c = if (is.finite(ld)) ld else -Inf)
}

# Build power-warped quadrature nodes (t_val, log_w) for int_{sgn*t > 0} |t|^-1 f_T(t) g(t) dt
# when 1 < r_ord <= 2.5, warping BOTH lo = 0 and any singular finite upper endpoint (order < 1).
.ordered_inv_t_nodes <- function(law, sgn, r_ord, n_gl = 32L, extra = numeric(0)) {
  lo <- if (sgn > 0) max(0, law$lower) else max(0, -law$upper)
  hi <- if (sgn > 0) max(0, law$upper) else max(0, -law$lower)
  if (!(hi > lo)) return(list(t = numeric(0), log_w = numeric(0), inv_mass_error = 0))
  rule <- .density_gl_rule(n_gl)
  p_lo <- if (sgn > 0) BayesTools::bt_law_probability(law, lo)$below else BayesTools::bt_law_probability(law, -lo)$above
  p_hi <- if (sgn > 0) BayesTools::bt_law_probability(law, hi)$below else BayesTools::bt_law_probability(law, -hi)$above
  if (p_hi <= p_lo) return(list(t = numeric(0), log_w = numeric(0), inv_mass_error = 0))
  probs <- p_lo + (p_hi - p_lo) * c(1e-4, 1e-2, 0.05, 0.15, 0.35, 0.6, 0.85, 0.97, 1 - 1e-4)
  q_raw <- if (sgn > 0) BayesTools::bt_quantile(law, probs) else -BayesTools::bt_quantile(law, 1 - probs)
  q_ex <- sgn * extra
  q_extra <- c(0.01, 0.05, 0.2, 0.5, 1, 2, if (is.finite(hi)) 0.5 * (lo + hi), q_ex)
  q_all <- sort(unique(c(q_raw, q_extra)))
  q_all <- q_all[is.finite(q_all) & q_all > lo & q_all < hi]
  cap <- if (is.finite(hi)) hi else if (length(q_all)) max(q_all) else max(1, lo + 1)
  pts <- unique(c(lo, q_all, cap))
  pts <- pts[c(TRUE, diff(pts) > 1e-13 * max(1, abs(cap)))]
  if (pts[length(pts)] < cap) pts[length(pts)] <- cap

  end_side_hi <- if (sgn > 0) "upper" else "lower"
  as_hi <- if (is.finite(hi)) .ordered_law_end_asymp(law, end_side_hi) else NULL
  warp_hi <- !is.null(as_hi) && is.finite(as_hi$order) && as_hi$order < 1 - 1e-12 && hi > lo
  if (warp_hi && length(pts) < 3L) pts <- c(lo, 0.5 * (lo + hi), hi)

  t_list <- list()
  lw_list <- list()
  start_p <- 1L
  if (lo == 0 && is.finite(r_ord) && r_ord > 1 && r_ord <= 2.5 && length(pts) >= 2L) {
    alpha_w <- r_ord - 1
    log_c0 <- .ordered_law_zero_log_c(law, r_ord)
    max_w_idx <- if (warp_hi) max(2L, length(pts) - 1L) else length(pts)
    b_warp <- pts[min(max_w_idx, 4L)]
    v_max <- b_warp^alpha_w
    v_pts <- sort(unique(c(0, v_max * c(1e-3, 1e-2, 0.05, 0.2, 0.5, 1),
                           pts[pts > 0 & pts <= b_warp]^alpha_w)))
    v_pts <- v_pts[c(TRUE, diff(v_pts) > 1e-13 * max(1, v_max))]
    if (v_pts[length(v_pts)] < v_max) v_pts[length(v_pts)] <- v_max
    for (k in seq_len(length(v_pts) - 1L)) {
      va <- v_pts[k]; vb <- v_pts[k + 1L]
      if (!(vb > va)) next
      v <- va + (vb - va) * rule$x
      x_mag <- v^(1 / alpha_w)
      deep <- x_mag <= 1e-250
      lw <- rep(-Inf, length(v))
      if (any(!deep)) {
        ld <- BayesTools::bt_log_density(law, sgn * x_mag[!deep])
        lw[!deep] <- log(vb - va) + log(rule$w[!deep]) + ld - log(alpha_w) - log(v[!deep])
      }
      if (any(deep) && is.finite(log_c0)) {
        lw[deep] <- log(vb - va) + log(rule$w[deep]) + log_c0 - log(alpha_w)
        x_mag[deep] <- 0
      }
      ok <- is.finite(lw)
      if (any(ok)) {
        t_list[[length(t_list) + 1L]] <- sgn * x_mag[ok]
        lw_list[[length(lw_list) + 1L]] <- lw[ok]
      }
    }
    start_p <- match(b_warp, pts)
  }
  if (start_p < length(pts)) {
    hi_idx <- length(pts)
    if (warp_hi) {
      cand_hi <- which(pts <= hi - 0.25 * (hi - lo))
      hi_idx <- if (length(cand_hi)) max(start_p, max(cand_hi)) else start_p
      if (hi_idx >= length(pts)) hi_idx <- max(start_p, length(pts) - 1L)
    }
    if (hi_idx > start_p) {
      for (p in seq.int(start_p, hi_idx - 1L)) {
        a0 <- pts[p]; b0 <- pts[p + 1L]
        if (!(b0 > a0)) next
        x_mag <- a0 + (b0 - a0) * rule$x
        ld <- BayesTools::bt_log_density(law, sgn * x_mag)
        lw <- log(b0 - a0) + log(rule$w) + ld - log(x_mag)
        ok <- is.finite(lw) & x_mag > 0
        if (any(ok)) {
          t_list[[length(t_list) + 1L]] <- sgn * x_mag[ok]
          lw_list[[length(lw_list) + 1L]] <- lw[ok]
        }
      }
    }
    if (warp_hi && hi_idx < length(pts)) {
      a_warp <- pts[hi_idx]
      q_s <- as_hi$order
      z_max <- (hi - a_warp)^q_s
      inner_hi <- pts[pts > a_warp & pts < hi]
      z_pts <- sort(unique(c(0, z_max * c(1e-3, 1e-2, 0.05, 0.2, 0.5, 1), (hi - inner_hi)^q_s)))
      z_pts <- z_pts[is.finite(z_pts) & z_pts >= 0 & z_pts <= z_max]
      z_pts <- z_pts[c(TRUE, diff(z_pts) > 1e-13 * max(1, z_max))]
      if (z_pts[length(z_pts)] < z_max) z_pts[length(z_pts)] <- z_max
      for (k in seq_len(length(z_pts) - 1L)) {
        za <- z_pts[k]; zb <- z_pts[k + 1L]
        if (!(zb > za)) next
        zv <- za + (zb - za) * rule$x
        log_s <- (1 / q_s) * log(zv)
        small <- log_s < log(1e-12 * max(1, abs(hi)))
        x_mag <- ifelse(small, hi, hi - exp(log_s))
        lw <- rep(-Inf, length(zv))
        if (any(small) && is.finite(as_hi$log_c)) {
          lw[small] <- log(zb - za) + log(rule$w[small]) + as_hi$log_c - log(q_s) - log(hi)
        }
        if (any(!small)) {
          lw[!small] <- log(zb - za) + log(rule$w[!small]) +
            BayesTools::bt_log_density(law, sgn * x_mag[!small]) -
            log(q_s) + (1 / q_s - 1) * log(zv[!small]) - log(x_mag[!small])
        }
        ok <- is.finite(lw) & x_mag > 0
        if (any(ok)) {
          t_list[[length(t_list) + 1L]] <- sgn * x_mag[ok]
          lw_list[[length(lw_list) + 1L]] <- lw[ok]
        }
      }
    }
  }
  if (!is.finite(hi)) {
    u_tail <- rule$x
    x_mag <- cap / u_tail
    ld <- BayesTools::bt_log_density(law, sgn * x_mag)
    lw <- log(rule$w) + ld - log(u_tail)
    ok <- is.finite(lw)
    if (any(ok)) {
      t_list[[length(t_list) + 1L]] <- sgn * x_mag[ok]
      lw_list[[length(lw_list) + 1L]] <- lw[ok]
    }
  }
  t_out <- unlist(t_list, use.names = FALSE)
  lw_out <- unlist(lw_list, use.names = FALSE)
  inv_mass_err <- 0
  if (length(lw_out)) {
    if (identical(law$distribution, "beta") && law$lower == 0 && law$upper == 1 && sgn > 0 && law$parameters$alpha > 1) {
      exact_m <- (law$parameters$alpha + law$parameters$beta - 1) / (law$parameters$alpha - 1)
      inv_mass_err <- abs(sum(exp(lw_out)) - exact_m) / exact_m
    } else if (identical(law$distribution, "gamma") && law$lower == 0 && !is.finite(law$upper) && sgn > 0 && law$parameters$shape > 1) {
      exact_m <- law$parameters$rate / (law$parameters$shape - 1)
      inv_mass_err <- abs(sum(exp(lw_out)) - exact_m) / exact_m
    }
  }
  list(t = t_out, log_w = lw_out, inv_mass_error = inv_mass_err)
}

# Build composite quadrature nodes (t, log_w) for int f_T(t) g(t) dt over the
# full support of a scalar prior law, with endpoint power-warping and peak knots.
.ordered_prior_t_nodes <- function(law, n_gl = 24L, extra = numeric(0)) {
  lo <- law$lower; hi <- law$upper
  rule <- .density_gl_rule(n_gl)
  probs <- c(1e-4, 1e-2, 0.05, 0.15, 0.35, 0.5, 0.65, 0.85, 0.95, 0.99, 1 - 1e-4)
  qs <- BayesTools::bt_quantile(law, probs)
  mid_f <- if (is.finite(lo) && is.finite(hi)) 0.5 * (lo + hi) else numeric(0)
  q_all <- sort(unique(c(qs, mid_f, extra)))
  q_all <- q_all[is.finite(q_all) & q_all > lo & q_all < hi]
  if (!length(q_all)) {
    mid <- if (is.finite(lo) && is.finite(hi)) 0.5 * (lo + hi) else if (is.finite(lo)) lo + 1 else if (is.finite(hi)) hi - 1 else 0
    q_all <- mid
  }
  cap_lo <- if (is.finite(lo)) lo else min(q_all)
  cap_hi <- if (is.finite(hi)) hi else max(q_all)
  pts <- sort(unique(c(cap_lo, q_all, cap_hi)))
  pts <- pts[c(TRUE, diff(pts) > 1e-13 * max(1, abs(cap_lo), abs(cap_hi)))]
  if (pts[length(pts)] < cap_hi) pts[length(pts)] <- cap_hi

  as_lo <- if (is.finite(lo)) .ordered_law_end_asymp(law, "lower") else NULL
  as_hi <- if (is.finite(hi)) .ordered_law_end_asymp(law, "upper") else NULL
  warp_lo <- !is.null(as_lo) && is.finite(as_lo$order) && as_lo$order < 1 - 1e-12 && cap_hi > cap_lo
  warp_hi <- !is.null(as_hi) && is.finite(as_hi$order) && as_hi$order < 1 - 1e-12 && cap_hi > cap_lo

  t_list <- list(); lw_list <- list()
  # Lower infinite tail: t = cap_lo - span * (1 - u) / u
  if (!is.finite(lo)) {
    span <- max(1, cap_hi - cap_lo)
    u_t <- rule$x
    tv <- cap_lo - span * (1 - u_t) / u_t
    ld <- BayesTools::bt_log_density(law, tv)
    lw <- log(rule$w) + ld + log(span) - 2 * log(u_t)
    ok <- is.finite(lw)
    if (any(ok)) { t_list[[length(t_list) + 1L]] <- tv[ok]; lw_list[[length(lw_list) + 1L]] <- lw[ok] }
  }
  span_c <- cap_hi - cap_lo
  lo_idx <- 1L
  hi_idx <- length(pts)
  if (warp_lo && length(pts) >= 2L) {
    lim_lo <- if (warp_hi) cap_lo + 0.5 * span_c else cap_lo + 0.35 * span_c
    cand_lo <- which(pts >= lim_lo)
    lo_idx <- if (length(cand_lo)) min(cand_lo) else length(pts)
    if (warp_hi && lo_idx >= length(pts)) lo_idx <- max(2L, length(pts) - 1L)
    if (lo_idx < 2L) lo_idx <- 2L
    b_warp <- pts[lo_idx]
    q_s <- as_lo$order
    z_max <- (b_warp - cap_lo)^q_s
    inner_lo <- pts[pts > cap_lo & pts < b_warp]
    z_pts <- sort(unique(c(0, z_max * c(1e-3, 1e-2, 0.05, 0.2, 0.5, 1), (inner_lo - cap_lo)^q_s)))
    z_pts <- z_pts[is.finite(z_pts) & z_pts >= 0 & z_pts <= z_max]
    z_pts <- z_pts[c(TRUE, diff(z_pts) > 1e-13 * max(1, z_max))]
    if (z_pts[length(z_pts)] < z_max) z_pts[length(z_pts)] <- z_max
    for (k in seq_len(length(z_pts) - 1L)) {
      za <- z_pts[k]; zb <- z_pts[k + 1L]
      if (!(zb > za)) next
      zv <- za + (zb - za) * rule$x
      log_s <- (1 / q_s) * log(zv)
      small <- log_s < log(1e-12 * max(1, abs(cap_lo)))
      tv <- ifelse(small, cap_lo, cap_lo + exp(log_s))
      lw <- rep(-Inf, length(zv))
      if (any(small) && is.finite(as_lo$log_c)) {
        lw[small] <- log(zb - za) + log(rule$w[small]) + as_lo$log_c - log(q_s)
      }
      if (any(!small)) {
        lw[!small] <- log(zb - za) + log(rule$w[!small]) +
          BayesTools::bt_log_density(law, tv[!small]) - log(q_s) + (1 / q_s - 1) * log(zv[!small])
      }
      ok <- is.finite(lw)
      if (any(ok)) { t_list[[length(t_list) + 1L]] <- tv[ok]; lw_list[[length(lw_list) + 1L]] <- lw[ok] }
    }
  }
  if (warp_hi && length(pts) >= 2L && lo_idx < length(pts)) {
    lim_hi <- if (warp_lo) cap_lo + 0.5 * span_c else cap_hi - 0.35 * span_c
    cand_hi <- which(pts <= lim_hi)
    hi_idx <- if (length(cand_hi)) max(lo_idx, max(cand_hi)) else lo_idx
    if (hi_idx >= length(pts)) hi_idx <- max(lo_idx, length(pts) - 1L)
  }
  if (hi_idx > lo_idx) {
    for (p in seq.int(lo_idx, hi_idx - 1L)) {
      a0 <- pts[p]; b0 <- pts[p + 1L]
      if (!(b0 > a0)) next
      tv <- a0 + (b0 - a0) * rule$x
      lw <- log(b0 - a0) + log(rule$w) + BayesTools::bt_log_density(law, tv)
      ok <- is.finite(lw)
      if (any(ok)) { t_list[[length(t_list) + 1L]] <- tv[ok]; lw_list[[length(lw_list) + 1L]] <- lw[ok] }
    }
  }
  if (warp_hi && hi_idx < length(pts)) {
    a_warp <- pts[hi_idx]
    q_s <- as_hi$order
    z_max <- (cap_hi - a_warp)^q_s
    inner_hi <- pts[pts > a_warp & pts < cap_hi]
    z_pts <- sort(unique(c(0, z_max * c(1e-3, 1e-2, 0.05, 0.2, 0.5, 1), (cap_hi - inner_hi)^q_s)))
    z_pts <- z_pts[is.finite(z_pts) & z_pts >= 0 & z_pts <= z_max]
    z_pts <- z_pts[c(TRUE, diff(z_pts) > 1e-13 * max(1, z_max))]
    if (z_pts[length(z_pts)] < z_max) z_pts[length(z_pts)] <- z_max
    for (k in seq_len(length(z_pts) - 1L)) {
      za <- z_pts[k]; zb <- z_pts[k + 1L]
      if (!(zb > za)) next
      zv <- za + (zb - za) * rule$x
      log_s <- (1 / q_s) * log(zv)
      small <- log_s < log(1e-12 * max(1, abs(cap_hi)))
      tv <- ifelse(small, cap_hi, cap_hi - exp(log_s))
      lw <- rep(-Inf, length(zv))
      if (any(small) && is.finite(as_hi$log_c)) {
        lw[small] <- log(zb - za) + log(rule$w[small]) + as_hi$log_c - log(q_s)
      }
      if (any(!small)) {
        lw[!small] <- log(zb - za) + log(rule$w[!small]) +
          BayesTools::bt_log_density(law, tv[!small]) - log(q_s) + (1 / q_s - 1) * log(zv[!small])
      }
      ok <- is.finite(lw)
      if (any(ok)) { t_list[[length(t_list) + 1L]] <- tv[ok]; lw_list[[length(lw_list) + 1L]] <- lw[ok] }
    }
  }
  if (!is.finite(hi)) {
    span <- max(1, cap_hi - cap_lo)
    u_t <- rule$x
    tv <- cap_hi + span * (1 - u_t) / u_t
    ld <- BayesTools::bt_log_density(law, tv)
    lw <- log(rule$w) + ld + log(span) - 2 * log(u_t)
    ok <- is.finite(lw)
    if (any(ok)) { t_list[[length(t_list) + 1L]] <- tv[ok]; lw_list[[length(lw_list) + 1L]] <- lw[ok] }
  }
  list(t = unlist(t_list, use.names = FALSE), log_w = unlist(lw_list, use.names = FALSE))
}

.log_norm_01_mass <- function(mu, sd) {
  a <- (0 - mu) / sd
  b <- (1 - mu) / sd
  use_right <- mu < 0
  lo <- ifelse(use_right, -b, a)
  hi <- ifelse(use_right, -a, b)
  lp_hi <- stats::pnorm(hi, log.p = TRUE)
  lp_lo <- stats::pnorm(lo, log.p = TRUE)
  lp_hi + log1p(-exp(lp_lo - lp_hi))
}

.row_pure_gaussian_info <- function(a, row_id, eta0, tau0) {
  if (!identical(a$family, "normal") || !is.null(a$V) || !is.null(a$selection)) return(NULL)
  dr <- a$draws[row_id, , drop = FALSE]
  if (!is.null(a$bias) && identical(a$bias$kind[dr[1L, "bias_indicator"]], "selection")) return(NULL)
  eta0_m <- matrix(eta0, 1L, length(eta0))
  tau0_m <- matrix(tau0, 1L, length(tau0))
  ll0 <- .conditional_loglik(a, row_id, eta0_m, tau0_m)
  mean_obs <- as.numeric(.bias_shift(a, dr, .cluster_location(a, dr, eta0_m, tau0_m)))
  inv_var <- 1 / (as.numeric(.within(a, dr, tau0_m))^2 + a$se^2)
  if (!is.null(a$weights)) inv_var <- inv_var * a$weights
  list(ll0 = ll0, resid0 = a$y - mean_obs, inv_var = inv_var)
}

.logsumexp_w <- function(log_terms) {
  mx <- max(log_terms)
  if (!is.finite(mx)) return(-Inf)
  mx + log(sum(exp(log_terms - mx)))
}

.ordered_subset_rel_shares <- function(draws_row, unit, I1, I0, alpha) {
  if (!is.null(unit$logits) && all(unit$logits %in% colnames(draws_row))) {
    L <- as.numeric(draws_row[1L, unit$logits])
    k <- length(unit$ids)
    log_s <- numeric(k)
    cum_rem <- 0
    for (j in seq_len(k - 1L)) {
      log_s[j] <- cum_rem + stats::plogis(L[j], log.p = TRUE)
      cum_rem <- cum_rem + stats::plogis(-L[j], log.p = TRUE)
    }
    log_s[k] <- cum_rem
    norm_sub <- function(idx) {
      ls <- log_s[idx]
      mx <- max(ls)
      if (!is.finite(mx)) return(alpha[idx] / sum(alpha[idx]))
      p <- exp(ls - mx)
      p / sum(p)
    }
    return(list(v1 = norm_sub(I1), v0 = norm_sub(I0)))
  }
  sh <- as.numeric(draws_row[1L, unit$shares])
  s1 <- sum(sh[I1]); s0 <- sum(sh[I0])
  v1 <- if (s1 > 0) sh[I1] / s1 else alpha[I1] / sum(alpha[I1])
  v0 <- if (s0 > 0) sh[I0] / s0 else alpha[I0] / sum(alpha[I0])
  list(v1 = v1, v0 = v0)
}

.ordered_shared_zero_log_ratio <- function(a, row_ids, unit, c_vec, alpha, A, B,
                                           T_override = NULL) {
  I1 <- which(c_vec != 0)
  I0 <- which(c_vec == 0)
  n_k <- length(unit$ids)
  split_units <- Filter(function(u) {
    u$law$distribution == "ordered" && identical(u$split, unit$split)
  }, a$fit$model$structured$units)
  other_units <- Filter(function(u) !identical(u$total, unit$total), split_units)
  if (is.null(T_override) && !length(other_units)) return(numeric(length(row_ids)))
  if (any(vapply(split_units, function(u) length(u$component) > 0L, logical(1)))) {
    .density_stop("Shared ordered allocation with component-scale units is unsupported at zero.", kind = "method")
  }
  n_num <- .density_beta_nodes(A - 1, B, n_gl = 32L)
  n_den <- .density_beta_nodes(A, B, n_gl = 32L)
  u_all <- c(n_num$u, n_den$u)
  m_num <- length(n_num$u)
  m_all <- length(u_all)
  loc_all <- .location(a)[row_ids, , drop = FALSE]
  tau_all <- .tau_draws(a)[row_ids, , drop = FALSE]
  X_loc <- a$design$matrix
  X_sc <- if (!is.null(a$scale)) a$scale$matrix else NULL
  override_ids <- if (!is.null(T_override)) colnames(T_override) else character()
  log_R <- numeric(length(row_ids))
  for (k in seq_along(row_ids)) {
    r <- row_ids[k]
    dr <- a$draws[r, , drop = FALSE]
    rel <- .ordered_subset_rel_shares(dr, unit, I1, I0, alpha)
    w_cur <- as.numeric(.ordered_unit_shares(dr, unit))
    w1 <- numeric(n_k); w1[I1] <- rel$v1
    w0 <- numeric(n_k); w0[I0] <- rel$v0
    d_eta_base <- numeric(ncol(loc_all))
    d_eta_slope <- numeric(ncol(loc_all))
    d_sc_base <- numeric(ncol(tau_all))
    d_sc_slope <- numeric(ncol(tau_all))
    for (u2 in split_units) {
      T2_cur <- dr[1L, u2$total]
      T2_new <- if (u2$total %in% override_ids) {
        T_override[k, u2$total]
      } else if (is.null(T_override) && identical(u2$total, unit$total)) {
        0
      } else {
        T2_cur
      }
      if (T2_cur == 0 && T2_new == 0) next
      if (!isTRUE(u2$scale_component)) {
        X2 <- X_loc[, u2$ids, drop = FALSE]
        d_eta_base <- d_eta_base + as.numeric(X2 %*% (T2_new * w0 - T2_cur * w_cur))
        if (T2_new != 0) d_eta_slope <- d_eta_slope + T2_new * as.numeric(X2 %*% (w1 - w0))
      } else {
        X2 <- X_sc[, u2$ids, drop = FALSE]
        d_sc_base <- d_sc_base + as.numeric(X2 %*% (T2_new * w0 - T2_cur * w_cur))
        if (T2_new != 0) d_sc_slope <- d_sc_slope + T2_new * as.numeric(X2 %*% (w1 - w0))
      }
    }
    eta0 <- loc_all[k, ] + d_eta_base
    eta_mat <- matrix(eta0, m_all, length(eta0), byrow = TRUE) + outer(u_all, d_eta_slope)
    if (any(d_sc_base != 0) || any(d_sc_slope != 0)) {
      sc_shift <- matrix(d_sc_base, m_all, ncol(tau_all), byrow = TRUE) + outer(u_all, d_sc_slope)
      tau_mat <- matrix(tau_all[k, ], m_all, ncol(tau_all), byrow = TRUE) * exp(sc_shift)
    } else {
      tau_mat <- matrix(tau_all[k, ], m_all, ncol(tau_all), byrow = TRUE)
    }
    ll <- .conditional_loglik(a, rep(r, m_all), eta_mat, tau_mat)
    ll_num <- ll[seq_len(m_num)]
    ll_den <- ll[seq.int(m_num + 1L, m_all)]
    mx_n <- max(ll_num); mx_d <- max(ll_den)
    log_R[k] <- (mx_n + log(sum(n_num$w * exp(ll_num - mx_n)))) -
      (mx_d + log(sum(n_den$w * exp(ll_den - mx_d))))
  }
  log_R
}

# Exact 2D joint Rao-Blackwellized (T, U) integrator for zero-boundary
# inverse-moment regimes (onesign A = 1 with 1 < r <= 2.5, or mixed-sign
# affine-Beta with 1 < r <= 2.5) and bounded product endpoints (B + q_end == 1).
# Integrates BOTH T and U jointly given (rel_shares, eta_i) so neither 1/T
# nor 1/Z(U) is ever averaged over MCMC draws.
.ordered_joint_tu_plan <- function(a, unit, c_vec, alpha, offset_vec, rows, method,
                                   mode = c("zero", "endpoint", "target"), u_eval = 0,
                                   signed_direction = TRUE, end_corners = NULL,
                                   y_target = NULL, law_T = unit$law$total) {
  mode <- match.arg(mode)
  vals <- sort(unique(c_vec))
  if (mode %in% c("endpoint", "target")) {
    I1 <- which(c_vec == vals[2L]); I0 <- which(c_vec == vals[1L])
    A <- sum(alpha[I1]); B <- sum(alpha[I0])
  } else if (signed_direction) {
    I1 <- which(c_vec != 0); I0 <- which(c_vec == 0)
    A <- sum(alpha[I1]); B <- sum(alpha[I0])
  } else {
    I1 <- which(c_vec == vals[2L]); I0 <- which(c_vec == vals[1L])
    A <- sum(alpha[I1]); B <- sum(alpha[I0])
  }
  n_k <- length(unit$ids)
  n <- length(rows)
  draws <- a$draws[rows, , drop = FALSE]
  split_units <- Filter(function(u) u$law$distribution == "ordered" && identical(u$split, unit$split),
                        a$fit$model$structured$units)
  if (any(vapply(split_units, function(u) length(u$component) > 0L, logical(1)))) {
    .density_stop("Ordered component-scale joint chart is unsupported.", kind = "method")
  }
  r_ord <- .ordered_law_zero_order(law_T)
  has_pos <- law_T$upper > 0
  has_neg <- law_T$lower < 0
  two_sided_zero <- isTRUE(mode == "zero" && signed_direction && has_pos && has_neg)

  w_cur_mat <- .ordered_unit_shares(draws, unit)
  u_cur <- rowSums(w_cur_mat[, I1, drop = FALSE])
  T_cur <- draws[, unit$total]
  extra_t <- as.numeric(stats::quantile(T_cur, probs = c(0.01, 0.05, 0.15, 0.35, 0.5, 0.65, 0.85, 0.95, 0.99), names = FALSE))
  extra_u <- as.numeric(stats::quantile(u_cur, probs = c(0.01, 0.05, 0.15, 0.35, 0.5, 0.65, 0.85, 0.95, 0.99), names = FALSE))

  loc_all <- .location(a)[rows, , drop = FALSE]
  tau_all <- .tau_draws(a)[rows, , drop = FALSE]
  X_loc <- a$design$matrix
  X_sc <- if (!is.null(a$scale)) a$scale$matrix else NULL
  w0_mat <- w1_mat <- matrix(0, n, n_k)
  for (k in seq_len(n)) {
    rel <- .ordered_subset_rel_shares(draws[k, , drop = FALSE], unit, I1, I0, alpha)
    w1_mat[k, I1] <- rel$v1
    w0_mat[k, I0] <- rel$v0
  }
  s_tilde_vec <- if (mode == "zero" && signed_direction) {
    as.numeric(w1_mat %*% c_vec)
  } else {
    as.numeric((w1_mat - w0_mat) %*% c_vec)
  }
  any_sc_split <- any(vapply(split_units, function(u2) isTRUE(u2$scale_component), logical(1)))
  is_unif_u <- abs(A - 1) <= 1e-12 && abs(B - 1) <= 1e-12
  can_dedup <- identical(a$family, "normal") && is.null(a$V) && is.null(a$bias) && is.null(a$mv) && is.null(a$selection) && is.null(a$cluster)

  eval_joint_rows <- function(idx, sgn_mode) {
    m_i <- length(idx)
    # Precompute base eta0, tau0, and linear T/U slopes per draw in idx:
    # For any (t, u): w(u) = w0 + u * (w1 - w0).
    # eta(t, u) = eta_base + t * s_t0 + u * s_u0 + t * u * s_tu
    loc_split_ids <- unlist(lapply(split_units, function(u2) if (!isTRUE(u2$scale_component)) u2$ids))
    loc_col_idx <- match(loc_split_ids, colnames(X_loc))
    zeroed_loc <- FALSE
    if (length(loc_split_ids) > 0L && all(!is.na(loc_col_idx)) &&
        !any(unlist(a$model$aliases) %in% loc_split_ids)) {
      contrib_sub <- BayesTools::bt_contributions(a$model, a$draws[rows[idx], , drop = FALSE])
      if (ncol(contrib_sub) == ncol(X_loc)) {
        contrib_sub[, loc_col_idx] <- 0
        eta_base <- contrib_sub %*% t(X_loc)
        zeroed_loc <- TRUE
      }
    }
    if (!zeroed_loc) eta_base <- loc_all[idx, , drop = FALSE]
    sc_base <- matrix(0, m_i, ncol(tau_all))
    s_t0 <- matrix(0, m_i, ncol(eta_base))
    s_u0 <- matrix(0, m_i, ncol(eta_base))
    s_tu <- matrix(0, m_i, ncol(eta_base))
    sc_t0 <- sc_u0 <- sc_tu <- NULL
    if (any_sc_split) {
      sc_t0 <- matrix(0, m_i, ncol(tau_all))
      sc_u0 <- matrix(0, m_i, ncol(tau_all))
      sc_tu <- matrix(0, m_i, ncol(tau_all))
    }
    w0_i <- w0_mat[idx, , drop = FALSE]
    dw10_i <- w1_mat[idx, , drop = FALSE] - w0_i
    w_cur_i <- w_cur_mat[idx, , drop = FALSE]
    for (u2 in split_units) {
      T2 <- draws[idx, u2$total]
      is_foc <- identical(u2$total, unit$total)
      if (!isTRUE(u2$scale_component)) {
        X2 <- X_loc[, u2$ids, drop = FALSE]
        if (!zeroed_loc) eta_base <- eta_base - (T2 * w_cur_i) %*% t(X2)
        if (is_foc) {
          s_t0 <- s_t0 + w0_i %*% t(X2)
          s_tu <- s_tu + dw10_i %*% t(X2)
        } else {
          eta_base <- eta_base + (T2 * w0_i) %*% t(X2)
          s_u0 <- s_u0 + (T2 * dw10_i) %*% t(X2)
        }
      } else {
        X2 <- X_sc[, u2$ids, drop = FALSE]
        sc_base <- sc_base - (T2 * w_cur_i) %*% t(X2)
        if (is_foc) {
          sc_t0 <- sc_t0 + w0_i %*% t(X2)
          sc_tu <- sc_tu + dw10_i %*% t(X2)
        } else {
          sc_base <- sc_base + (T2 * w0_i) %*% t(X2)
          sc_u0 <- sc_u0 + (T2 * dw10_i) %*% t(X2)
        }
      }
    }
    tau_base <- tau_all[idx, , drop = FALSE]
    if (any_sc_split) tau_base <- tau_base * exp(sc_base)

    if (can_dedup) {
      sig_mat <- cbind(eta_base, tau_base, s_t0, s_u0, s_tu, sc_t0, sc_u0, sc_tu, s_tilde_vec[idx])
      keys <- vapply(seq_len(nrow(sig_mat)), function(ii) digest::digest(sig_mat[ii, ], algo = "xxhash64"), "")
      uniq_k <- unique(keys)
      uniq_idx <- match(uniq_k, keys)
      map_back <- match(keys, uniq_k)
    } else {
      uniq_idx <- seq_len(m_i)
      map_back <- seq_len(m_i)
    }

    eval_one_res <- function(k, n_gl_t, n_gl_u) {
      r <- rows[idx[k]]
      ginfo <- if (!any_sc_split) .row_pure_gaussian_info(a, r, eta_base[k, ], tau_base[k, ]) else NULL

      eval_ll_pair <- function(t_v, u_v) {
        m_p <- length(t_v)
        if (!is.null(ginfo)) {
          # Precompute exact scalar quadratic coefficients in (t, u, t*u) without
          # allocating an m_p x n_obs design matrix.
          w_r <- ginfo$inv_var * ginfo$resid0
          iv <- ginfo$inv_var
          s1 <- s_t0[k, ]; s2 <- s_u0[k, ]; s3 <- s_tu[k, ]
          tu <- t_v * u_v
          lin <- t_v * sum(w_r * s1) + u_v * sum(w_r * s2) + tu * sum(w_r * s3)
          quad <- t_v^2 * sum(iv * s1^2) + u_v^2 * sum(iv * s2^2) + tu^2 * sum(iv * s3^2) +
            2 * (t_v * u_v * sum(iv * s1 * s2) + t_v * tu * sum(iv * s1 * s3) + u_v * tu * sum(iv * s2 * s3))
          return(ginfo$ll0 + lin - 0.5 * quad)
        }
        d_eta <- outer(t_v, s_t0[k, ]) + outer(u_v, s_u0[k, ]) + outer(t_v * u_v, s_tu[k, ])
        eta_q <- sweep(d_eta, 2L, eta_base[k, ], "+")
        tau_q <- matrix(tau_base[k, ], m_p, ncol(tau_base), byrow = TRUE)
        if (any_sc_split) {
          d_sc <- outer(t_v, sc_t0[k, ]) + outer(u_v, sc_u0[k, ]) + outer(t_v * u_v, sc_tu[k, ])
          tau_q <- tau_q * exp(d_sc)
        }
        .conditional_loglik(a, rep(r, m_p), eta_q, tau_q)
      }

      # 1. Numerator log_N
      inv_err <- 0
      if (mode == "endpoint") {
        c_terms <- vapply(end_corners, function(cs) {
          cs$log_f_end + eval_ll_pair(cs$t_end, cs$u_end)
        }, numeric(1))
        log_N <- .logsumexp_w(c_terms)
      } else if (mode == "target") {
        tn <- .ordered_2val_target_t_nodes(law_T, y_target, vals[1L], vals[2L], A, B,
                                           n_gl = n_gl_t, extra_t = extra_t)
        if (!length(tn$t)) {
          log_N <- -Inf
        } else {
          ll_n <- eval_ll_pair(tn$t, tn$u)
          log_N <- .logsumexp_w(tn$log_w + ll_n)
        }
      } else {
        st_k <- abs(s_tilde_vec[idx[k]])
        log_sf_k <- if (signed_direction) {
          log(B) - log(st_k)
        } else {
          stats::dbeta(u_eval, A, B, log = TRUE) - log(st_k)
        }
        np <- if (has_pos && (sgn_mode >= 0)) .ordered_inv_t_nodes(law_T, 1, r_ord, n_gl = n_gl_t, extra = extra_t) else list(t = numeric(0), log_w = numeric(0), inv_mass_error = 0)
        nn <- if (has_neg && (sgn_mode <= 0)) .ordered_inv_t_nodes(law_T, -1, r_ord, n_gl = n_gl_t, extra = extra_t) else list(t = numeric(0), log_w = numeric(0), inv_mass_error = 0)
        inv_err <- max(np$inv_mass_error, nn$inv_mass_error)
        t_n <- c(np$t, nn$t)
        lw_n <- c(np$log_w, nn$log_w)
        if (!length(t_n)) {
          log_N <- -Inf
        } else {
          ll_n <- eval_ll_pair(t_n, rep(u_eval, length(t_n)))
          log_N <- log_sf_k + .logsumexp_w(lw_n + ll_n)
          if (two_sided_zero && sgn_mode == 0) log_N <- log(0.5) + log_N
        }
      }

      # 2. Denominator log_Z = log int f_T(t) [int_0^1 f_U(u) L(t, u) du] dt
      nt <- .ordered_prior_t_nodes(law_T, n_gl = n_gl_t, extra = extra_t)
      t_z <- nt$t; lw_z <- nt$log_w
      if (!length(t_z)) return(list(val = -Inf, mass_err = Inf))
      mass_err <- max(abs(sum(exp(lw_z)) - 1), inv_err)
      if (!is.null(ginfo) && is_unif_u) {
        # Exact closed-form inner u-integral for Gaussian likelihood + Uniform(0,1) share.
        m_t <- length(t_z)
        d_eta0 <- outer(t_z, s_t0[k, ])
        su_t <- matrix(s_u0[k, ], m_t, ncol(eta_base), byrow = TRUE) + outer(t_z, s_tu[k, ])
        res_t <- sweep(-d_eta0, 2L, ginfo$resid0, "+")
        ll_t0 <- ginfo$ll0 + as.numeric(d_eta0 %*% (ginfo$inv_var * ginfo$resid0)) -
          0.5 * as.numeric((d_eta0^2) %*% ginfo$inv_var)
        b_u <- as.numeric((res_t * su_t) %*% ginfo$inv_var)
        a_u <- as.numeric((su_t^2) %*% ginfo$inv_var)
        log_inner <- ll_t0
        pos_a <- a_u > 1e-14
        if (any(pos_a)) {
          aa <- a_u[pos_a]; bb <- b_u[pos_a]
          mu_u <- bb / aa; sd_u <- 1 / sqrt(aa)
          log_inner[pos_a] <- ll_t0[pos_a] + 0.5 * bb^2 / aa +
            0.5 * log(2 * pi / aa) + .log_norm_01_mass(mu_u, sd_u)
        }
        log_Z <- .logsumexp_w(lw_z + log_inner)
      } else {
        nu <- .density_beta_nodes(A, B, n_gl = n_gl_u, extra = extra_u)
        mass_err <- max(mass_err, nu$mass_error)
        u_z <- nu$u; lw_u <- log(nu$w)
        # Evaluate 2D grid in bounded chunks to keep peak memory small.
        m_t <- length(t_z); m_u <- length(u_z)
        log_inner <- numeric(m_t)
        for (ti in seq_len(m_t)) {
          ll_u <- eval_ll_pair(rep(t_z[ti], m_u), u_z)
          log_inner[ti] <- .logsumexp_w(lw_u + ll_u)
        }
        log_Z <- .logsumexp_w(lw_z + log_inner)
      }
      if (!is.finite(log_N) || !is.finite(log_Z)) return(list(val = -Inf, mass_err = mass_err))
      list(val = log_N - log_Z, mass_err = mass_err)
    }

    ld_u <- numeric(length(uniq_idx))
    qerr_u <- numeric(length(uniq_idx))
    for (ui in seq_along(uniq_idx)) {
      k <- uniq_idx[ui]
      rc <- eval_one_res(k, 16L, 12L)
      rf <- eval_one_res(k, 32L, 24L)
      v_c <- rc$val; v_f <- rf$val
      err <- max(rf$mass_err, if (is.finite(v_f) && is.finite(v_c)) abs(expm1(v_f - v_c)) else if (v_f == -Inf && v_c == -Inf) 0 else Inf)
      if (!is.finite(err) || err >= 0.025) {
        rf2 <- eval_one_res(k, 64L, 40L)
        v_f2 <- rf2$val
        err2 <- max(rf2$mass_err, if (is.finite(v_f2) && is.finite(v_f)) abs(expm1(v_f2 - v_f)) else Inf)
        if (is.finite(v_f2) && (!is.finite(err) || err2 < err)) {
          v_f <- v_f2
          err <- err2
        }
      }
      ld_u[ui] <- v_f
      qerr_u[ui] <- err
    }
    list(log_density = ld_u[map_back], quadrature_error = max(qerr_u, na.rm = TRUE))
  }

  proj <- .ordered_unit_proj(draws, unit, c_vec)
  x_direct <- T_cur
  attr(x_direct, "bt_direct_only") <- TRUE
  inverse <- function(i, t_vec) {
    m <- length(i)
    sgn_mode <- if (two_sided_zero) {
      dir <- t_vec[1L]
      if (dir == 0) 0 else {
        a_sgn <- sign(s_tilde_vec[i[1L]])
        if (dir * a_sgn > 0) 1 else -1
      }
    } else if (mode == "zero" && signed_direction) {
      if (has_pos) 1 else -1
    } else 0
    res <- eval_joint_rows(i, sgn_mode)
    list(value = numeric(m), log_jacobian = numeric(m),
         log_density = res$log_density, quadrature_error = res$quadrature_error)
  }
  list(x = x_direct, log_kernel = NULL, gaussian = cbind(rep(0, n), rep(1, n)),
       lower = rep(-Inf, n), upper = rep(Inf, n), nuisance = NULL,
       inverse = inverse, display = offset_vec + T_cur * proj$s,
       log_link = FALSE, two_sided_zero = two_sided_zero)
}

# Exact 2D joint Rao-Blackwellized (W, U) zero evaluator for 1+ ordered units on
# one shared simplex with common zero-allocation coordinates I0 and A = sum(alpha[I1]) > 1.
# Integrates BOTH W = sum_k s_tilde_k T_k and U = sum_{I1} pi_j jointly given (D, rel_shares, eta)
# so neither 1/U nor 1/Z(U) is ever averaged over MCMC draws.
.ordered_joint_wu_zero_eval <- function(a, row_ids, entries, alpha, I1, I0, A, B) {
  model <- a$fit$model
  unit0 <- entries[[1L]]$unit
  n_k <- length(unit0$ids)
  m_u <- length(entries)
  n <- length(row_ids)
  split_units <- Filter(function(u) u$law$distribution == "ordered" && identical(u$split, unit0$split),
                        model$structured$units)
  if (any(vapply(split_units, function(u) length(u$component) > 0L, logical(1)))) {
    .density_stop("Shared ordered allocation with component-scale units is unsupported at zero.", kind = "method")
  }
  any_sc_split <- any(vapply(split_units, function(u2) isTRUE(u2$scale_component), logical(1)))
  draws <- a$draws[row_ids, , drop = FALSE]
  w_cur_all <- .ordered_unit_shares(draws, unit0)
  u_cur_all <- rowSums(w_cur_all[, I1, drop = FALSE])
  extra_u <- as.numeric(stats::quantile(u_cur_all, probs = c(0.01, 0.05, 0.15, 0.35, 0.5, 0.65, 0.85, 0.95, 0.99), names = FALSE))

  loc_all <- .location(a)[row_ids, , drop = FALSE]
  tau_all <- .tau_draws(a)[row_ids, , drop = FALSE]
  X_loc <- a$design$matrix
  X_sc <- if (!is.null(a$scale)) a$scale$matrix else NULL
  foc_totals <- vapply(entries, function(e) e$unit$total, "")

  # Precompute active component law and moving flag per (row, entry), honoring bt_mixture choices.
  laws_row <- vector("list", m_u)
  moving_mat <- matrix(FALSE, n, m_u)
  for (ei in seq_len(m_u)) {
    u_e <- entries[[ei]]$unit
    l_on <- u_e$law$total
    l_off <- if (u_e$ids[1L] %in% names(model$nulls)) model$nulls[[u_e$ids[1L]]] else NULL
    rl <- .coordinate_row_laws(a, row_ids, u_e$total, u_e$term, l_on, l_off)
    laws_row[[ei]] <- rl
    moving_mat[, ei] <- rl$moving
  }

  # Posterior scale estimate of W for fallback non-Gaussian 1D w-quadrature.
  W_post_est <- numeric(n)
  rel_list <- vector("list", n)
  for (k in seq_len(n)) {
    rel <- .ordered_subset_rel_shares(draws[k, , drop = FALSE], unit0, I1, I0, alpha)
    rel_list[[k]] <- rel
    s_t <- vapply(entries, function(e) sum(rel$v1 * e$c_vec[I1]), numeric(1))
    W_post_est[k] <- sum(s_t * as.numeric(draws[k, foc_totals]))
  }
  extra_w <- as.numeric(stats::quantile(W_post_est, probs = c(0.05, 0.25, 0.5, 0.75, 0.95), names = FALSE))
  extra_t_list <- lapply(seq_len(m_u), function(ei) {
    as.numeric(stats::quantile(draws[, foc_totals[ei]], probs = c(0.05, 0.25, 0.5, 0.75, 0.95), names = FALSE))
  })

  n_num_c <- .density_beta_nodes(A - 1, B, n_gl = 16L, extra = extra_u)
  n_num_f <- .density_beta_nodes(A - 1, B, n_gl = 32L, extra = extra_u)
  n_den_c <- .density_beta_nodes(A, B, n_gl = 16L, extra = extra_u)
  n_den_f <- .density_beta_nodes(A, B, n_gl = 32L, extra = extra_u)
  log_inv_u_const <- log((A + B - 1) / (A - 1))

  ld_out <- rep(-Inf, n)
  max_qerr <- 0
  can_dedup <- identical(a$family, "normal") && is.null(a$V) && is.null(a$bias) && is.null(a$mv) && is.null(a$selection) && is.null(a$cluster)
  dedup_cache <- if (can_dedup) new.env(hash = TRUE, parent = emptyenv()) else NULL

  for (k in seq_len(n)) {
    r <- row_ids[k]
    dr <- draws[k, , drop = FALSE]
    rel <- rel_list[[k]]
    w_cur <- as.numeric(w_cur_all[k, ])
    w1 <- numeric(n_k); w1[I1] <- rel$v1
    w0 <- numeric(n_k); w0[I0] <- rel$v0
    dw10 <- w1 - w0

    s_tilde <- vapply(entries, function(e) sum(rel$v1 * e$c_vec[I1]), numeric(1))
    mv <- moving_mat[k, ] & (abs(s_tilde) > 0)
    if (!any(mv)) next
    mv_idx <- which(mv)
    T_cur <- as.numeric(dr[1L, foc_totals])
    s_scale <- max(abs(s_tilde[mv_idx]))
    s_norm <- s_tilde / s_scale
    W_cur <- sum(s_tilde * T_cur)
    if (length(mv_idx) == 1L) {
      e0 <- mv_idx[1L]
      T_zero <- T_cur
      fixed_sum <- if (m_u > 1L) sum(s_norm[-e0] * T_cur[-e0]) else 0
      T_zero[e0] <- if (fixed_sum == 0) 0 else -fixed_sum / s_norm[e0]
      d_vec <- numeric(m_u)
      d_vec[e0] <- 1 / s_tilde[e0]
    } else {
      denom_n <- sum(s_norm[mv_idx]^2)
      W_norm <- sum(s_norm * T_cur)
      d_norm <- ifelse(mv, s_norm / denom_n, 0)
      T_zero <- T_cur - W_norm * d_norm
      d_vec <- d_norm / s_scale
    }

    # Gather active component laws for moving focal entries and check prior support & Gaussianity.
    active_laws <- lapply(mv_idx, function(ei) {
      laws_row[[ei]]$laws[[laws_row[[ei]]$law_key[k]]]
    })
    lp_0 <- sum(vapply(seq_along(mv_idx), function(j) {
      BayesTools::bt_log_density(active_laws[[j]], T_zero[mv_idx[j]])
    }, numeric(1)))
    if (is.na(lp_0) || lp_0 == Inf) {
      .density_stop("The ordered contrast zero ordinate is infinite.", kind = "method")
    }
    if (lp_0 == -Inf) {
      ld_out[k] <- -Inf
      next
    }
    w_lo <- -Inf; w_hi <- Inf
    all_untrunc_norm <- TRUE
    a_P <- 0; b_P <- 0
    for (j in seq_along(mv_idx)) {
      ei <- mv_idx[j]
      lw <- active_laws[[j]]
      dj <- d_vec[ei]
      b1 <- (lw$lower - T_zero[ei]) / dj
      b2 <- (lw$upper - T_zero[ei]) / dj
      w_lo <- max(w_lo, min(b1, b2))
      w_hi <- min(w_hi, max(b1, b2))
      if (identical(lw$distribution, "normal") && !is.finite(lw$lower) && !is.finite(lw$upper)) {
        sd_j <- lw$parameters$sd
        mu_j <- lw$parameters$mean
        a_P <- a_P + (dj / sd_j)^2
        b_P <- b_P + (mu_j - T_zero[ei]) * dj / sd_j^2
      } else {
        all_untrunc_norm <- FALSE
      }
    }

    # Build eta(w, u) = eta_00 + u * eta_01 + w * (s_w0 + u * s_w1)
    # and matching scale shifts if any split unit is a scale component.
    eta_00 <- loc_all[k, ]
    eta_01 <- numeric(length(eta_00))
    s_w0 <- numeric(length(eta_00))
    s_w1 <- numeric(length(eta_00))
    sc_00 <- numeric(ncol(tau_all))
    sc_01 <- numeric(ncol(tau_all))
    sc_w0 <- numeric(ncol(tau_all))
    sc_w1 <- numeric(ncol(tau_all))
    for (u2 in split_units) {
      T2_cur <- dr[1L, u2$total]
      mi <- match(u2$total, foc_totals)
      T2_0 <- if (!is.na(mi)) T_zero[mi] else T2_cur
      d2 <- if (!is.na(mi)) d_vec[mi] else 0
      if (!isTRUE(u2$scale_component)) {
        X2 <- X_loc[, u2$ids, drop = FALSE]
        eta_00 <- eta_00 + as.numeric(X2 %*% (T2_0 * w0 - T2_cur * w_cur))
        if (T2_0 != 0) eta_01 <- eta_01 + T2_0 * as.numeric(X2 %*% dw10)
        if (d2 != 0) {
          s_w0 <- s_w0 + d2 * as.numeric(X2 %*% w0)
          s_w1 <- s_w1 + d2 * as.numeric(X2 %*% dw10)
        }
      } else {
        X2 <- X_sc[, u2$ids, drop = FALSE]
        sc_00 <- sc_00 + as.numeric(X2 %*% (T2_0 * w0 - T2_cur * w_cur))
        if (T2_0 != 0) sc_01 <- sc_01 + T2_0 * as.numeric(X2 %*% dw10)
        if (d2 != 0) {
          sc_w0 <- sc_w0 + d2 * as.numeric(X2 %*% w0)
          sc_w1 <- sc_w1 + d2 * as.numeric(X2 %*% dw10)
        }
      }
    }
    tau_00 <- tau_all[k, ] * if (any_sc_split) exp(sc_00) else 1
    if (can_dedup) {
      lk_vec <- vapply(mv_idx, function(ei) laws_row[[ei]]$law_key[k], integer(1))
      sig_v <- c(eta_00, eta_01, s_w0, s_w1, sc_01, sc_w0, sc_w1, tau_00,
                 T_zero[mv_idx], d_vec[mv_idx], s_tilde[mv_idx], mv_idx, lk_vec)
      dkey <- digest::digest(sig_v, algo = "xxhash64")
      cached <- dedup_cache[[dkey]]
      if (!is.null(cached)) {
        ld_out[k] <- cached$ld
        if (is.finite(cached$err) || !is.finite(max_qerr)) max_qerr <- max(max_qerr, cached$err, na.rm = TRUE)
        next
      }
    }
    ginfo <- if (!any_sc_split) .row_pure_gaussian_info(a, r, eta_00, tau_00) else NULL
    u_const_at_w0 <- all(eta_01 == 0) && all(sc_01 == 0)
    g_wu <- Q_wu <- NULL
    if (!is.null(ginfo)) {
      S_wu <- cbind(eta_01, s_w0, s_w1)
      g_wu <- as.numeric(crossprod(S_wu, ginfo$inv_var * ginfo$resid0))
      Q_wu <- crossprod(S_wu, ginfo$inv_var * S_wu)
    }

    eval_one_pair <- function(n_num, n_den, n_gl_w) {
      # 1. Numerator
      if (u_const_at_w0) {
        ll0_val <- if (!is.null(ginfo)) ginfo$ll0 else {
          .conditional_loglik(a, r, matrix(eta_00, 1L), matrix(tau_00, 1L))
        }
        log_N <- lp_0 + log_inv_u_const + ll0_val
      } else {
        u_n <- n_num$u
        if (!is.null(ginfo)) {
          ll_n <- ginfo$ll0 + u_n * g_wu[1L] - 0.5 * u_n^2 * Q_wu[1L, 1L]
        } else {
          eta_n <- matrix(eta_00, length(u_n), length(eta_00), byrow = TRUE) + outer(u_n, eta_01)
          tau_n <- matrix(tau_00, length(u_n), length(tau_00), byrow = TRUE)
          if (any_sc_split) tau_n <- tau_n * exp(outer(u_n, sc_01))
          ll_n <- .conditional_loglik(a, rep(r, length(u_n)), eta_n, tau_n)
        }
        log_N <- lp_0 + log_inv_u_const + .logsumexp_w(log(n_num$w) + ll_n)
      }

      # 2. Denominator: int_0^1 f_Beta(A,B)(u) [int p_T(T_zero + w*d) L(w, u) dw] du
      u_d <- n_den$u
      mass_err <- max(n_num$mass_error, n_den$mass_error)
      if (!is.null(ginfo) && all_untrunc_norm) {
        ll_d0 <- ginfo$ll0 + u_d * g_wu[1L] - 0.5 * u_d^2 * Q_wu[1L, 1L]
        b_L <- (g_wu[2L] + u_d * g_wu[3L]) - u_d * (Q_wu[1L, 2L] + u_d * Q_wu[1L, 3L])
        a_L <- Q_wu[2L, 2L] + 2 * u_d * Q_wu[2L, 3L] + u_d^2 * Q_wu[3L, 3L]
        prec <- a_P + a_L
        rhs <- b_P + b_L
        log_Zw <- lp_0 + ll_d0 + 0.5 * log(2 * pi / prec) + 0.5 * rhs^2 / prec
        log_Z <- .logsumexp_w(log(n_den$w) + log_Zw)
      } else {
        if (length(mv_idx) == 1L) {
          # Exact scale-invariant prior-quantile & endpoint-warped 1D quadrature in T,
          # mapped to w = (t - T_zero[e0]) * s_tilde[e0] with Jacobian |s_tilde[e0]|.
          e0 <- mv_idx[1L]
          nt <- .ordered_prior_t_nodes(active_laws[[1L]], n_gl = n_gl_w,
                                       extra = c(T_zero[e0], extra_t_list[[e0]]))
          mass_err <- max(mass_err, abs(sum(exp(nt$log_w)) - 1))
          w_grid <- (nt$t - T_zero[e0]) * s_tilde[e0]
          lw_tot <- nt$log_w + log(abs(s_tilde[e0]))
        } else {
          # General scale-invariant 1D composite GL quadrature in w over [w_lo, w_hi].
          rule_w <- .density_gl_rule(n_gl_w)
          sd_w <- stats::sd(W_post_est)
          if (!is.finite(sd_w)) sd_w <- 0
          w_span <- if (is.finite(w_lo) && is.finite(w_hi)) w_hi - w_lo else 0
          sc_w <- max(sd_w, abs(W_cur), 0.25 * w_span, s_scale * 1e-3)
          cand <- sort(unique(c(0, W_cur, extra_w, W_cur + sc_w * c(-6, -3, -1.5, -0.5, 0.5, 1.5, 3, 6))))
          cand <- cand[is.finite(cand) & cand > w_lo & cand < w_hi]
          cap_lo <- if (is.finite(w_lo)) w_lo else min(cand)
          cap_hi <- if (is.finite(w_hi)) w_hi else max(cand)
          w_pts <- sort(unique(c(cap_lo, cand, cap_hi)))
          w_pts <- w_pts[c(TRUE, diff(w_pts) > 1e-12 * max(abs(cap_hi - cap_lo), abs(cap_lo), abs(cap_hi), .Machine$double.eps))]
          w_vec_l <- lw_vec_l <- list()
          if (!is.finite(w_lo)) {
            sp <- max(cap_hi - cap_lo, sc_w)
            wv <- cap_lo - sp * (1 - rule_w$x) / rule_w$x
            w_vec_l[[length(w_vec_l) + 1L]] <- wv
            lw_vec_l[[length(lw_vec_l) + 1L]] <- log(rule_w$w) + log(sp) - 2 * log(rule_w$x)
          }
          for (p in seq_len(length(w_pts) - 1L)) {
            a0 <- w_pts[p]; b0 <- w_pts[p + 1L]
            if (!(b0 > a0)) next
            w_vec_l[[length(w_vec_l) + 1L]] <- a0 + (b0 - a0) * rule_w$x
            lw_vec_l[[length(lw_vec_l) + 1L]] <- log(b0 - a0) + log(rule_w$w)
          }
          if (!is.finite(w_hi)) {
            sp <- max(cap_hi - cap_lo, sc_w)
            wv <- cap_hi + sp * (1 - rule_w$x) / rule_w$x
            w_vec_l[[length(w_vec_l) + 1L]] <- wv
            lw_vec_l[[length(lw_vec_l) + 1L]] <- log(rule_w$w) + log(sp) - 2 * log(rule_w$x)
          }
          w_grid <- unlist(w_vec_l, use.names = FALSE)
          lw_grid <- unlist(lw_vec_l, use.names = FALSE)
          lp_w <- numeric(length(w_grid))
          for (j in seq_along(mv_idx)) {
            ei <- mv_idx[j]
            lp_w <- lp_w + BayesTools::bt_log_density(active_laws[[j]], T_zero[ei] + w_grid * d_vec[ei])
          }
          ok_w <- is.finite(lp_w) & is.finite(lw_grid)
          w_grid <- w_grid[ok_w]; lw_tot <- lw_grid[ok_w] + lp_w[ok_w]
        }
        log_Zw <- numeric(length(u_d))
        if (!is.null(ginfo)) {
          c0_u <- ginfo$ll0 + u_d * g_wu[1L] - 0.5 * u_d^2 * Q_wu[1L, 1L]
          c1_u <- (g_wu[2L] + u_d * g_wu[3L]) - u_d * (Q_wu[1L, 2L] + u_d * Q_wu[1L, 3L])
          c2_u <- Q_wu[2L, 2L] + 2 * u_d * Q_wu[2L, 3L] + u_d^2 * Q_wu[3L, 3L]
          w_sq <- 0.5 * w_grid^2
          for (ui in seq_along(u_d)) {
            log_Zw[ui] <- c0_u[ui] + .logsumexp_w(lw_tot + w_grid * c1_u[ui] - w_sq * c2_u[ui])
          }
        } else {
          for (ui in seq_along(u_d)) {
            uj <- u_d[ui]
            eta_w <- matrix(eta_00 + uj * eta_01, length(w_grid), length(eta_00), byrow = TRUE) +
              outer(w_grid, s_w0 + uj * s_w1)
            tau_w <- matrix(tau_00, length(w_grid), length(tau_00), byrow = TRUE)
            if (any_sc_split) {
              tau_w <- tau_w * exp(matrix(uj * sc_01, length(w_grid), length(sc_01), byrow = TRUE) +
                                     outer(w_grid, sc_w0 + uj * sc_w1))
            }
            ll_w <- .conditional_loglik(a, rep(r, length(w_grid)), eta_w, tau_w)
            log_Zw[ui] <- .logsumexp_w(lw_tot + ll_w)
          }
        }
        log_Z <- .logsumexp_w(log(n_den$w) + log_Zw)
      }
      if (!is.finite(log_N) || !is.finite(log_Z)) return(list(val = -Inf, mass_err = mass_err))
      list(val = log_N - log_Z, mass_err = mass_err)
    }

    rc <- eval_one_pair(n_num_c, n_den_c, 12L)
    rf <- eval_one_pair(n_num_f, n_den_f, 24L)
    v_c <- rc$val; v_f <- rf$val
    err <- max(rf$mass_err, if (is.finite(v_f) && is.finite(v_c)) abs(expm1(v_f - v_c)) else if (v_f == -Inf && v_c == -Inf) 0 else Inf)
    if (!is.finite(err) || err >= 0.025) {
      n_num_f2 <- .density_beta_nodes(A - 1, B, n_gl = 48L, extra = extra_u)
      n_den_f2 <- .density_beta_nodes(A, B, n_gl = 48L, extra = extra_u)
      rf2 <- eval_one_pair(n_num_f2, n_den_f2, 32L)
      v_f2 <- rf2$val
      err2 <- max(rf2$mass_err, if (is.finite(v_f2) && is.finite(v_f)) abs(expm1(v_f2 - v_f)) else Inf)
      if (is.finite(v_f2) && (!is.finite(err) || err2 < err)) {
        v_f <- v_f2
        err <- err2
      }
    }
    if (can_dedup) dedup_cache[[dkey]] <- list(ld = v_f, err = err)
    ld_out[k] <- v_f
    if (is.finite(err) || !is.finite(max_qerr)) max_qerr <- max(max_qerr, err, na.rm = TRUE)
  }
  list(log_density = ld_out, quadrature_error = max_qerr)
}

# Exact 2D (U, V) or 3D (T, U, V) joint Rao-Blackwellized zero chart for mixed-sign 3+
# component contrasts Y = T * U * ((s_pos + s_neg) * V - s_neg) = 0 with A1 = A_pos + A_neg > 1
# and r_ord > 1 (integrating T jointly whenever 1 < r_ord <= 2.5 so 1/|T| is never averaged over draws).
.ordered_joint_uv_zero_plan <- function(a, unit, c_vec, alpha, offset_vec, rows, method,
                                        mode = c("zero", "endpoint", "target"), end_corners = NULL,
                                        y_target = 0, law_T = unit$law$total) {
  mode <- match.arg(mode)
  if (mode == "endpoint") {
    vals3 <- sort(unique(c_vec))
    I_zero <- which(c_vec == vals3[1L])
    I_neg <- which(c_vec == vals3[2L])
    I_pos <- which(c_vec == vals3[3L])
    A0 <- sum(alpha[I_zero])
    A_neg <- sum(alpha[I_neg])
    A_pos <- sum(alpha[I_pos])
    has_zero <- TRUE
    A1 <- A_pos + A_neg
    r_ord <- Inf
    integrate_t <- TRUE
  } else {
    I_pos <- which(c_vec > 0)
    I_neg <- which(c_vec < 0)
    I_zero <- which(c_vec == 0)
    A_pos <- sum(alpha[I_pos])
    A_neg <- sum(alpha[I_neg])
    has_zero <- length(I_zero) > 0L
    A1 <- A_pos + A_neg
    A0 <- if (has_zero) sum(alpha[I_zero]) else 0
    if (mode == "zero") {
      if (has_zero && A1 <= 1 + 1e-12) {
        .density_stop("The mixed-sign ordered contrast zero ordinate is infinite.", kind = "method")
      }
      r_ord <- .ordered_law_zero_order(law_T)
      if (!(r_ord > 1 + 1e-12)) {
        .density_stop("The mixed-sign ordered contrast zero ordinate is infinite.", kind = "method")
      }
      integrate_t <- is.finite(r_ord) && r_ord <= 2.5
    } else {
      r_ord <- Inf
      integrate_t <- FALSE
    }
  }
  has_pos <- law_T$upper > 0
  has_neg <- law_T$lower < 0
  n_k <- length(unit$ids)
  n <- length(rows)
  draws <- a$draws[rows, , drop = FALSE]
  split_units <- Filter(function(u) u$law$distribution == "ordered" && identical(u$split, unit$split),
                        a$fit$model$structured$units)
  if (any(vapply(split_units, function(u) length(u$component) > 0L, logical(1)))) {
    .density_stop("Ordered component-scale zero chart is unsupported.", kind = "method")
  }
  any_sc_split <- any(vapply(split_units, function(u2) isTRUE(u2$scale_component), logical(1)))
  peak_knots <- function(z, lo = -Inf, hi = Inf) {
    qs <- as.numeric(stats::quantile(z, probs = c(0.005, 0.02, 0.05, 0.15, 0.3, 0.5, 0.7, 0.85, 0.95, 0.98, 0.995), names = FALSE))
    mu <- mean(z); sd_z <- stats::sd(z)
    sp <- if (is.finite(sd_z) && sd_z > 0) mu + sd_z * c(-4, -2, -1, 0, 1, 2, 4) else mu
    out <- sort(unique(c(qs, sp)))
    out[is.finite(out) & out > lo & out < hi]
  }
  is_conc_vec <- function(z, lo = -Inf, hi = Inf) {
    sd_z <- stats::sd(z)
    if (!is.finite(sd_z) || sd_z <= 0) return(FALSE)
    if (is.finite(lo) && is.finite(hi)) sd_z < 0.08 * (hi - lo) else sd_z < 0.15 * max(1, abs(mean(z)))
  }
  peak_knots_3d <- function(z, lo = -Inf, hi = Inf) {
    if (is_conc_vec(z, lo, hi)) return(peak_knots(z, lo, hi))
    qs <- as.numeric(stats::quantile(z, probs = c(0.25, 0.5, 0.75), names = FALSE))
    qs[is.finite(qs) & qs > lo & qs < hi]
  }
  w_cur_mat <- .ordered_unit_shares(draws, unit)
  u_cur <- rowSums(w_cur_mat[, c(I_pos, I_neg), drop = FALSE])
  v_cur <- ifelse(u_cur > 0, rowSums(w_cur_mat[, I_pos, drop = FALSE]) / u_cur, 0.5)
  extra_u <- peak_knots(u_cur, 0, 1)
  extra_v <- peak_knots(v_cur, 0, 1)
  extra_u_3d <- peak_knots_3d(u_cur, 0, 1)
  extra_v_3d <- peak_knots_3d(v_cur, 0, 1)

  T_foc <- draws[, unit$total]
  extra_t <- peak_knots(T_foc, law_T$lower, law_T$upper)
  extra_t_3d <- peak_knots_3d(T_foc, law_T$lower, law_T$upper)
  any_conc_3d <- is_conc_vec(u_cur, 0, 1) || is_conc_vec(v_cur, 0, 1) ||
    is_conc_vec(T_foc, law_T$lower, law_T$upper)
  loc_all <- .location(a)[rows, , drop = FALSE]
  tau_all <- .tau_draws(a)[rows, , drop = FALSE]
  X_loc <- a$design$matrix
  X_sc <- if (!is.null(a$scale)) a$scale$matrix else NULL
  can_dedup <- integrate_t && identical(a$family, "normal") && is.null(a$V) && is.null(a$bias) && is.null(a$mv) && is.null(a$selection) && is.null(a$cluster)

  norm_sub_row <- function(dr, idx) {
    if (!length(idx)) return(numeric(0))
    if (!is.null(unit$logits) && all(unit$logits %in% colnames(dr))) {
      L <- as.numeric(dr[1L, unit$logits])
      log_s <- numeric(n_k)
      cum_rem <- 0
      for (j in seq_len(n_k - 1L)) {
        log_s[j] <- cum_rem + stats::plogis(L[j], log.p = TRUE)
        cum_rem <- cum_rem + stats::plogis(-L[j], log.p = TRUE)
      }
      log_s[n_k] <- cum_rem
      ls <- log_s[idx]
      mx <- max(ls)
      if (!is.finite(mx)) return(alpha[idx] / sum(alpha[idx]))
      p <- exp(ls - mx)
      return(p / sum(p))
    }
    sh <- as.numeric(dr[1L, unit$shares])
    s <- sum(sh[idx])
    if (s > 0) sh[idx] / s else alpha[idx] / sum(alpha[idx])
  }

  eval_uv_rows <- function(idx) {
    m_i <- length(idx)
    if (!integrate_t) {
      ld_out <- rep(-Inf, m_i)
      max_qerr <- 0
      nv_c <- .density_beta_nodes(A_pos, A_neg, n_gl = 16L, extra = extra_v)
      nv_f <- .density_beta_nodes(A_pos, A_neg, n_gl = 32L, extra = extra_v)
      if (has_zero) {
        if (mode == "zero") {
          nu_num_c <- .density_beta_nodes(A1 - 1, A0, n_gl = 12L, extra = extra_u)
          nu_num_f <- .density_beta_nodes(A1 - 1, A0, n_gl = 24L, extra = extra_u)
          log_inv_u <- log((A1 + A0 - 1) / (A1 - 1))
        }
        nu_den_c <- .density_beta_nodes(A1, A0, n_gl = 8L, extra = extra_u)
        nu_den_f <- .density_beta_nodes(A1, A0, n_gl = 16L, extra = extra_u)
        nv_den_c <- .density_beta_nodes(A_pos, A_neg, n_gl = 8L, extra = extra_v)
        nv_den_f <- .density_beta_nodes(A_pos, A_neg, n_gl = 16L, extra = extra_v)
      }
      for (kk in seq_len(m_i)) {
        k <- idx[kk]
        r <- rows[k]
        tk <- T_foc[k]
        if (!is.finite(tk) || abs(tk) <= 0) next
        dr <- draws[k, , drop = FALSE]
        w_pos <- numeric(n_k); w_pos[I_pos] <- norm_sub_row(dr, I_pos)
        w_neg <- numeric(n_k); w_neg[I_neg] <- norm_sub_row(dr, I_neg)
        w_zero <- numeric(n_k); if (has_zero) w_zero[I_zero] <- norm_sub_row(dr, I_zero)
        s_pos <- sum(w_pos[I_pos] * c_vec[I_pos])
        s_neg <- sum(w_neg[I_neg] * (-c_vec[I_neg]))
        s_tot <- s_pos + s_neg
        if (mode == "target") {
          s_tar <- y_target / tk
          if (!has_zero) {
            v0 <- (s_neg + s_tar) / s_tot
            if (!is.finite(v0) || v0 <= 0 || v0 >= 1) next
            log_fv0 <- stats::dbeta(v0, A_pos, A_neg, log = TRUE) - log(abs(tk)) - log(s_tot)
          } else {
            u_min <- if (s_tar > 0) s_tar / s_pos else (-s_tar) / s_neg
            if (!is.finite(u_min) || u_min <= 0 || u_min >= 1) next
            z_ex <- c((extra_u - u_min) / (1 - u_min),
                      (u_min * c(1, 3, 10, 30, 100, 1e3, 1e4, 1e5, 1e6)) / (1 - u_min))
            z_ex <- sort(unique(z_ex[is.finite(z_ex) & z_ex > 0 & z_ex < 1]))
            p_lo_t <- if (s_tar > 0) A_neg else A_pos
            nz_t_c <- .density_beta_nodes(p_lo_t, A0, n_gl = 12L, extra = z_ex)
            nz_t_f <- .density_beta_nodes(p_lo_t, A0, n_gl = 24L, extra = z_ex)
          }
        } else {
          v0 <- s_neg / s_tot
          log_fv0 <- stats::dbeta(v0, A_pos, A_neg, log = TRUE) - log(abs(tk)) - log(s_tot)
        }
        w_cur <- as.numeric(w_cur_mat[k, ])

        eta_b <- loc_all[k, ]
        s_u <- numeric(length(eta_b))
        s_uv <- numeric(length(eta_b))
        sc_b <- numeric(ncol(tau_all))
        sc_u <- numeric(ncol(tau_all))
        sc_uv <- numeric(ncol(tau_all))
        for (u2 in split_units) {
          T2 <- dr[1L, u2$total]
          if (T2 == 0) next
          if (!isTRUE(u2$scale_component)) {
            X2 <- X_loc[, u2$ids, drop = FALSE]
            eta_b <- eta_b + T2 * as.numeric(X2 %*% (w_zero - w_cur))
            s_u <- s_u + T2 * as.numeric(X2 %*% (w_neg - w_zero))
            s_uv <- s_uv + T2 * as.numeric(X2 %*% (w_pos - w_neg))
          } else {
            X2 <- X_sc[, u2$ids, drop = FALSE]
            sc_b <- sc_b + T2 * as.numeric(X2 %*% (w_zero - w_cur))
            sc_u <- sc_u + T2 * as.numeric(X2 %*% (w_neg - w_zero))
            sc_uv <- sc_uv + T2 * as.numeric(X2 %*% (w_pos - w_neg))
          }
        }
        tau_b <- tau_all[k, ] * if (any_sc_split) exp(sc_b) else 1
        ginfo <- if (!any_sc_split) .row_pure_gaussian_info(a, r, eta_b, tau_b) else NULL

        if (!is.null(ginfo)) {
          w_r <- ginfo$inv_var * ginfo$resid0
          iv <- ginfo$inv_var
          lin_u <- sum(w_r * s_u)
          lin_uv <- sum(w_r * s_uv)
          q_uu <- sum(iv * s_u^2)
          q_uuv <- sum(iv * s_u * s_uv)
          q_uvuv <- sum(iv * s_uv^2)
        }
        eval_ll_uv <- function(u_v, v_v) {
          if (!is.null(ginfo)) {
            uv <- u_v * v_v
            return(ginfo$ll0 + u_v * lin_u + uv * lin_uv -
                     0.5 * (u_v^2 * q_uu + 2 * u_v * uv * q_uuv + uv^2 * q_uvuv))
          }
          m_p <- length(u_v)
          d_e <- outer(u_v, s_u) + outer(u_v * v_v, s_uv)
          eta_q <- sweep(d_e, 2L, eta_b, "+")
          tau_q <- matrix(tau_b, m_p, length(tau_b), byrow = TRUE)
          if (any_sc_split) tau_q <- tau_q * exp(outer(u_v, sc_u) + outer(u_v * v_v, sc_uv))
          .conditional_loglik(a, rep(r, m_p), eta_q, tau_q)
        }

        eval_res <- function(fine) {
          if (!has_zero) {
            nv <- if (fine) nv_f else nv_c
            mass_err <- nv$mass_error
            log_N <- log_fv0 + eval_ll_uv(1, v0)
            ll_d <- eval_ll_uv(rep(1, length(nv$u)), nv$u)
            log_Z <- .logsumexp_w(log(nv$w) + ll_d)
          } else if (mode == "target") {
            nz_t <- if (fine) nz_t_f else nz_t_c
            nu_d <- if (fine) nu_den_f else nu_den_c
            nv_d <- if (fine) nv_den_f else nv_den_c
            mass_err <- max(nz_t$mass_error, nu_d$mass_error, nv_d$mass_error)
            u_n <- u_min + (1 - u_min) * nz_t$u
            v_n <- (s_neg * u_n + s_tar) / (s_tot * u_n)
            ll_n <- eval_ll_uv(u_n, v_n)
            log_const <- lbeta(p_lo_t, A0) - lbeta(A1, A0) - lbeta(A_pos, A_neg) -
              log(abs(tk)) - log(s_tot) + (A0 + p_lo_t - 1) * log1p(-u_min)
            if (s_tar > 0) {
              lw_n <- log(nz_t$w) + log_const + (A_neg - 1) * log(s_pos / s_tot) +
                (A_pos - 1) * log((s_neg * u_n + s_tar) / s_tot)
            } else {
              lw_n <- log(nz_t$w) + log_const + (A_pos - 1) * log(s_neg / s_tot) +
                (A_neg - 1) * log((s_pos * u_n - s_tar) / s_tot)
            }
            log_N <- .logsumexp_w(lw_n + ll_n)
            m_u2 <- length(nu_d$u); m_v2 <- length(nv_d$u)
            u_rep <- rep(nu_d$u, each = m_v2)
            v_rep <- rep(nv_d$u, times = m_u2)
            lw_rep <- rep(log(nu_d$w), each = m_v2) + rep(log(nv_d$w), times = m_u2)
            ll_d <- eval_ll_uv(u_rep, v_rep)
            log_Z <- .logsumexp_w(lw_rep + ll_d)
          } else {
            nu_n <- if (fine) nu_num_f else nu_num_c
            nu_d <- if (fine) nu_den_f else nu_den_c
            nv_d <- if (fine) nv_den_f else nv_den_c
            mass_err <- max(nu_n$mass_error, nu_d$mass_error, nv_d$mass_error)
            ll_n <- eval_ll_uv(nu_n$u, rep(v0, length(nu_n$u)))
            log_N <- log_fv0 + log_inv_u + .logsumexp_w(log(nu_n$w) + ll_n)
            m_u2 <- length(nu_d$u); m_v2 <- length(nv_d$u)
            u_rep <- rep(nu_d$u, each = m_v2)
            v_rep <- rep(nv_d$u, times = m_u2)
            lw_rep <- rep(log(nu_d$w), each = m_v2) + rep(log(nv_d$w), times = m_u2)
            ll_d <- eval_ll_uv(u_rep, v_rep)
            log_Z <- .logsumexp_w(lw_rep + ll_d)
          }
          if (!is.finite(log_N) || !is.finite(log_Z)) return(list(val = -Inf, mass_err = mass_err))
          list(val = log_N - log_Z, mass_err = mass_err)
        }
        rc <- eval_res(FALSE)
        rf <- eval_res(TRUE)
        vc <- rc$val; vf <- rf$val
        err <- max(rf$mass_err, if (is.finite(vf) && is.finite(vc)) abs(expm1(vf - vc)) else if (vf == -Inf && vc == -Inf) 0 else Inf)
        ld_out[kk] <- vf
        max_qerr <- max(max_qerr, err, na.rm = TRUE)
      }
      return(list(log_density = ld_out, quadrature_error = max_qerr))
    }

    # Joint 3D (T, U, V) (or 2D (T, V) when !has_zero) integration for 1 < r_ord <= 2.5.
    n_obs <- ncol(loc_all)
    n_tau <- ncol(tau_all)
    loc_split_ids <- unlist(lapply(split_units, function(u2) if (!isTRUE(u2$scale_component)) u2$ids))
    loc_col_idx <- match(loc_split_ids, colnames(X_loc))
    zeroed_loc <- FALSE
    if (length(loc_split_ids) > 0L && all(!is.na(loc_col_idx)) &&
        !any(unlist(a$model$aliases) %in% loc_split_ids)) {
      contrib_sub <- BayesTools::bt_contributions(a$model, a$draws[rows[idx], , drop = FALSE])
      if (ncol(contrib_sub) == ncol(X_loc)) {
        contrib_sub[, loc_col_idx] <- 0
        eta_b_mat <- contrib_sub %*% t(X_loc)
        zeroed_loc <- TRUE
      }
    }
    if (!zeroed_loc) eta_b_mat <- loc_all[idx, , drop = FALSE]
    s_u_mat <- s_uv_mat <- s_t_mat <- s_tu_mat <- s_tuv_mat <- matrix(0, m_i, n_obs)
    sc_b_mat <- matrix(0, m_i, n_tau)
    sc_u_mat <- sc_uv_mat <- sc_t_mat <- sc_tu_mat <- sc_tuv_mat <- NULL
    if (any_sc_split) {
      sc_u_mat <- sc_uv_mat <- sc_t_mat <- sc_tu_mat <- sc_tuv_mat <- matrix(0, m_i, n_tau)
    }
    s_pos_v <- s_neg_v <- numeric(m_i)
    w_pos_mat <- w_neg_mat <- w_zero_mat <- matrix(0, m_i, n_k)
    for (kk in seq_len(m_i)) {
      dr <- draws[idx[kk], , drop = FALSE]
      w_pos_mat[kk, I_pos] <- norm_sub_row(dr, I_pos)
      w_neg_mat[kk, I_neg] <- norm_sub_row(dr, I_neg)
      if (has_zero) w_zero_mat[kk, I_zero] <- norm_sub_row(dr, I_zero)
      s_pos_v[kk] <- sum(w_pos_mat[kk, I_pos] * c_vec[I_pos])
      s_neg_v[kk] <- sum(w_neg_mat[kk, I_neg] * (-c_vec[I_neg]))
    }
    w_cur_i <- w_cur_mat[idx, , drop = FALSE]
    dw_nz <- w_neg_mat - w_zero_mat
    dw_pn <- w_pos_mat - w_neg_mat
    for (u2 in split_units) {
      T2 <- draws[idx, u2$total]
      is_foc <- identical(u2$total, unit$total)
      if (!isTRUE(u2$scale_component)) {
        X2 <- X_loc[, u2$ids, drop = FALSE]
        if (!zeroed_loc) eta_b_mat <- eta_b_mat - (T2 * w_cur_i) %*% t(X2)
        if (is_foc) {
          s_t_mat <- s_t_mat + w_zero_mat %*% t(X2)
          s_tu_mat <- s_tu_mat + dw_nz %*% t(X2)
          s_tuv_mat <- s_tuv_mat + dw_pn %*% t(X2)
        } else {
          eta_b_mat <- eta_b_mat + (T2 * w_zero_mat) %*% t(X2)
          s_u_mat <- s_u_mat + (T2 * dw_nz) %*% t(X2)
          s_uv_mat <- s_uv_mat + (T2 * dw_pn) %*% t(X2)
        }
      } else {
        X2 <- X_sc[, u2$ids, drop = FALSE]
        sc_b_mat <- sc_b_mat - (T2 * w_cur_i) %*% t(X2)
        if (is_foc) {
          sc_t_mat <- sc_t_mat + w_zero_mat %*% t(X2)
          sc_tu_mat <- sc_tu_mat + dw_nz %*% t(X2)
          sc_tuv_mat <- sc_tuv_mat + dw_pn %*% t(X2)
        } else {
          sc_b_mat <- sc_b_mat + (T2 * w_zero_mat) %*% t(X2)
          sc_u_mat <- sc_u_mat + (T2 * dw_nz) %*% t(X2)
          sc_uv_mat <- sc_uv_mat + (T2 * dw_pn) %*% t(X2)
        }
      }
    }
    tau_b_mat <- tau_all[idx, , drop = FALSE]
    if (any_sc_split) tau_b_mat <- tau_b_mat * exp(sc_b_mat)

    if (can_dedup) {
      sig_mat <- cbind(eta_b_mat, tau_b_mat, s_u_mat, s_uv_mat, s_t_mat, s_tu_mat, s_tuv_mat,
                       sc_u_mat, sc_uv_mat, sc_t_mat, sc_tu_mat, sc_tuv_mat, s_pos_v, s_neg_v)
      keys <- vapply(seq_len(nrow(sig_mat)), function(ii) digest::digest(sig_mat[ii, ], algo = "xxhash64"), "")
      uniq_k <- unique(keys)
      uniq_idx <- match(uniq_k, keys)
      map_back <- match(keys, uniq_k)
    } else {
      uniq_idx <- seq_len(m_i)
      map_back <- seq_len(m_i)
    }

    log_inv_u <- if (mode == "zero" && has_zero) log((A1 + A0 - 1) / (A1 - 1)) else 0
    probs_3d <- c(0.1, 0.5, 0.9)

    build_res <- function(n_gl_t, n_gl_uv, n_gl_num_u, use_compact = TRUE) {
      ex_u <- if (use_compact) extra_u_3d else extra_u
      ex_v <- if (use_compact) extra_v_3d else extra_v
      ex_t <- if (use_compact) extra_t_3d else extra_t
      pr_uv <- if (use_compact) probs_3d else c(1e-2, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99)
      if (mode == "endpoint") {
        nt <- .ordered_prior_t_nodes(law_T, n_gl = n_gl_t, extra = ex_t)
        return(list(
          t_n = numeric(0), lw_n = numeric(0),
          t_z = nt$t, lw_z = nt$log_w,
          t_mass_err = abs(sum(exp(nt$log_w)) - 1),
          nu_n = NULL,
          nu_d = .density_beta_nodes(A1, A0, n_gl = n_gl_uv, extra = ex_u, probs = pr_uv, compact = use_compact),
          nv_d = .density_beta_nodes(A_pos, A_neg, n_gl = n_gl_uv, extra = ex_v, probs = pr_uv, compact = use_compact)
        ))
      }
      np <- if (has_pos) .ordered_inv_t_nodes(law_T, 1, r_ord, n_gl = n_gl_t, extra = ex_t) else list(t = numeric(0), log_w = numeric(0), inv_mass_error = 0)
      nn <- if (has_neg) .ordered_inv_t_nodes(law_T, -1, r_ord, n_gl = n_gl_t, extra = ex_t) else list(t = numeric(0), log_w = numeric(0), inv_mass_error = 0)
      nt <- .ordered_prior_t_nodes(law_T, n_gl = n_gl_t, extra = ex_t)
      list(
        t_n = c(np$t, nn$t), lw_n = c(np$log_w, nn$log_w),
        t_z = nt$t, lw_z = nt$log_w,
        t_mass_err = max(abs(sum(exp(nt$log_w)) - 1), np$inv_mass_error, nn$inv_mass_error),
        nu_n = if (has_zero) .density_beta_nodes(A1 - 1, A0, n_gl = n_gl_num_u, extra = extra_u) else NULL,
        nu_d = if (has_zero) .density_beta_nodes(A1, A0, n_gl = n_gl_uv, extra = ex_u, probs = pr_uv, compact = use_compact) else NULL,
        nv_d = .density_beta_nodes(A_pos, A_neg, n_gl = n_gl_uv, extra = ex_v, probs = pr_uv, compact = use_compact)
      )
    }
    if (any_conc_3d) {
      grid_c <- build_res(12L, 6L, 12L, use_compact = FALSE)
      grid_f <- build_res(24L, 12L, 24L, use_compact = FALSE)
    } else {
      grid_c <- build_res(10L, 6L, 12L, use_compact = TRUE)
      grid_f <- build_res(16L, 8L, 24L, use_compact = TRUE)
    }
    grid_f2 <- NULL

    eval_one_tuv <- function(kk, gr) {
      r <- rows[idx[kk]]
      if (mode == "zero") {
        s_pos <- s_pos_v[kk]; s_neg <- s_neg_v[kk]
        v0 <- s_neg / (s_pos + s_neg)
        log_fv0 <- stats::dbeta(v0, A_pos, A_neg, log = TRUE) - log(s_pos + s_neg)
      }
      eta_b <- eta_b_mat[kk, ]; tau_b <- tau_b_mat[kk, ]
      s_u <- s_u_mat[kk, ]; s_uv <- s_uv_mat[kk, ]
      s_t <- s_t_mat[kk, ]; s_tu <- s_tu_mat[kk, ]; s_tuv <- s_tuv_mat[kk, ]
      ginfo <- if (!any_sc_split) .row_pure_gaussian_info(a, r, eta_b, tau_b) else NULL
      mass_err <- max(gr$t_mass_err, gr$nv_d$mass_error,
                      if (!is.null(gr$nu_n)) gr$nu_n$mass_error else 0,
                      if (!is.null(gr$nu_d)) gr$nu_d$mass_error else 0)

      if (!is.null(ginfo)) {
        w_r <- ginfo$inv_var * ginfo$resid0
        iv <- ginfo$inv_var
        S_mat <- cbind(s_u, s_uv, s_t, s_tu, s_tuv)
        g_vec <- as.numeric(crossprod(S_mat, w_r))
        Q_mat <- crossprod(S_mat, iv * S_mat)
        # For fixed vector of (u, v) pairs, ll(t, u, v) = c0(u, v) + t * c1(u, v) - 0.5 * t^2 * c2(u, v).
        quad_in_t <- function(u_v, v_v) {
          uv <- u_v * v_v
          B0 <- cbind(u_v, uv)
          B1 <- cbind(rep(1, length(u_v)), u_v, uv)
          Q00 <- Q_mat[1:2, 1:2, drop = FALSE]
          Q01 <- Q_mat[1:2, 3:5, drop = FALSE]
          Q11 <- Q_mat[3:5, 3:5, drop = FALSE]
          c0 <- ginfo$ll0 + as.numeric(B0 %*% g_vec[1:2]) - 0.5 * rowSums((B0 %*% Q00) * B0)
          c1 <- as.numeric(B1 %*% g_vec[3:5]) - rowSums((B0 %*% Q01) * B1)
          c2 <- rowSums((B1 %*% Q11) * B1)
          list(c0 = c0, c1 = c1, c2 = c2)
        }
        int_over_t <- function(t_vec, lw_t, u_v, v_v, lw_uv) {
          m_t <- length(t_vec); m_uv <- length(u_v)
          if (!m_t || !m_uv) return(-Inf)
          qt <- quad_in_t(u_v, v_v)
          c0_w <- qt$c0 + lw_uv
          if (as.double(m_t) * m_uv <= 2.5e5) {
            M <- lw_t + tcrossprod(t_vec, qt$c1) - 0.5 * tcrossprod(t_vec^2, qt$c2) + rep(c0_w, each = m_t)
            return(.logsumexp_w(M))
          }
          lt <- numeric(m_t)
          for (ti in seq_len(m_t)) {
            tv <- t_vec[ti]
            lt[ti] <- lw_t[ti] + .logsumexp_w(c0_w + tv * qt$c1 - 0.5 * tv^2 * qt$c2)
          }
          .logsumexp_w(lt)
        }
      } else {
        sc_u <- if (any_sc_split) sc_u_mat[kk, ] else NULL
        sc_uv <- if (any_sc_split) sc_uv_mat[kk, ] else NULL
        sc_t <- if (any_sc_split) sc_t_mat[kk, ] else NULL
        sc_tu <- if (any_sc_split) sc_tu_mat[kk, ] else NULL
        sc_tuv <- if (any_sc_split) sc_tuv_mat[kk, ] else NULL
        int_over_t <- function(t_vec, lw_t, u_v, v_v, lw_uv) {
          if (!length(t_vec) || !length(u_v)) return(-Inf)
          uv <- u_v * v_v
          m_uv <- length(u_v)
          eta_uv0 <- sweep(outer(u_v, s_u) + outer(uv, s_uv), 2L, eta_b, "+")
          eta_uv1 <- sweep(outer(u_v, s_tu) + outer(uv, s_tuv), 2L, s_t, "+")
          if (any_sc_split) {
            sc_uv0 <- outer(u_v, sc_u) + outer(uv, sc_uv)
            sc_uv1 <- sweep(outer(u_v, sc_tu) + outer(uv, sc_tuv), 2L, sc_t, "+")
          }
          m_t <- length(t_vec)
          lt <- numeric(m_t)
          tau_base_m <- matrix(tau_b, m_uv, n_tau, byrow = TRUE)
          for (ti in seq_len(m_t)) {
            tv <- t_vec[ti]
            eta_q <- eta_uv0 + tv * eta_uv1
            tau_q <- if (any_sc_split) tau_base_m * exp(sc_uv0 + tv * sc_uv1) else tau_base_m
            ll <- .conditional_loglik(a, rep(r, m_uv), eta_q, tau_q)
            lt[ti] <- lw_t[ti] + .logsumexp_w(lw_uv + ll)
          }
          .logsumexp_w(lt)
        }
      }

      if (mode == "endpoint") {
        c_terms <- vapply(end_corners, function(cs) {
          u_c <- if (cs$is_hi) 1 else 0
          v_c <- if (cs$is_hi) 1 else 0
          cs$log_f_end + int_over_t(cs$t_end, 0, u_c, v_c, 0)
        }, numeric(1))
        log_N <- .logsumexp_w(c_terms)
        m_u2 <- length(gr$nu_d$u); m_v2 <- length(gr$nv_d$u)
        u_rep <- rep(gr$nu_d$u, each = m_v2)
        v_rep <- rep(gr$nv_d$u, times = m_u2)
        lw_rep <- rep(log(gr$nu_d$w), each = m_v2) + rep(log(gr$nv_d$w), times = m_u2)
        log_Z <- int_over_t(gr$t_z, gr$lw_z, u_rep, v_rep, lw_rep)
      } else if (!has_zero) {
        log_N <- log_fv0 + int_over_t(gr$t_n, gr$lw_n, 1, v0, 0)
        log_Z <- int_over_t(gr$t_z, gr$lw_z, rep(1, length(gr$nv_d$u)), gr$nv_d$u, log(gr$nv_d$w))
      } else {
        log_N <- log_fv0 + log_inv_u +
          int_over_t(gr$t_n, gr$lw_n, gr$nu_n$u, rep(v0, length(gr$nu_n$u)), log(gr$nu_n$w))
        m_u2 <- length(gr$nu_d$u); m_v2 <- length(gr$nv_d$u)
        u_rep <- rep(gr$nu_d$u, each = m_v2)
        v_rep <- rep(gr$nv_d$u, times = m_u2)
        lw_rep <- rep(log(gr$nu_d$w), each = m_v2) + rep(log(gr$nv_d$w), times = m_u2)
        log_Z <- int_over_t(gr$t_z, gr$lw_z, u_rep, v_rep, lw_rep)
      }
      if (!is.finite(log_N) || !is.finite(log_Z)) return(list(val = -Inf, mass_err = mass_err))
      list(val = log_N - log_Z, mass_err = mass_err)
    }

    ld_u <- numeric(length(uniq_idx))
    qerr_u <- numeric(length(uniq_idx))
    for (ui in seq_along(uniq_idx)) {
      kk <- uniq_idx[ui]
      rc <- eval_one_tuv(kk, grid_c)
      rf <- eval_one_tuv(kk, grid_f)
      vc <- rc$val; vf <- rf$val
      err <- max(rf$mass_err, if (is.finite(vf) && is.finite(vc)) abs(expm1(vf - vc)) else if (vf == -Inf && vc == -Inf) 0 else Inf)
      if (!is.finite(err) || err >= 0.01) {
        if (is.null(grid_f2)) grid_f2 <- build_res(24L, 14L, 36L, use_compact = FALSE)
        rf2 <- eval_one_tuv(kk, grid_f2)
        vf2 <- rf2$val
        err2 <- max(rf2$mass_err, if (is.finite(vf2) && is.finite(vf)) abs(expm1(vf2 - vf)) else Inf)
        if (is.finite(vf2) && (!is.finite(err) || err2 < err)) {
          vf <- vf2
          err <- err2
        }
      }
      ld_u[ui] <- vf
      qerr_u[ui] <- err
    }
    list(log_density = ld_u[map_back], quadrature_error = max(qerr_u, na.rm = TRUE))
  }

  proj <- .ordered_unit_proj(draws, unit, c_vec)
  x_direct <- T_foc
  attr(x_direct, "bt_direct_only") <- TRUE
  inverse <- function(i, t_vec) {
    m <- length(i)
    res <- eval_uv_rows(i)
    list(value = numeric(m), log_jacobian = numeric(m),
         log_density = res$log_density, quadrature_error = res$quadrature_error)
  }
  list(x = x_direct, log_kernel = NULL, gaussian = cbind(rep(0, n), rep(1, n)),
       lower = rep(-Inf, n), upper = rep(Inf, n), nuisance = NULL,
       inverse = inverse, display = offset_vec + T_foc * proj$s,
       log_link = FALSE, two_sided_zero = FALSE)
}

# Merge two disjoint branch plans into one single-call bt_ordinate plan,
# preserving exact chain order, combined population mass, ESS, and sampling budget.
.merge_ordinate_plans <- function(plan_a, idx_a, plan_b, idx_b, n, at_zero = NULL) {
  x <- numeric(n)
  x[idx_a] <- as.numeric(plan_a$x)
  x[idx_b] <- as.numeric(plan_b$x)
  st_a <- attr(plan_a$x, "bt_stratum", exact = TRUE)
  if (is.null(st_a)) st_a <- rep(1L, length(idx_a))
  st_b <- attr(plan_b$x, "bt_stratum", exact = TRUE)
  if (is.null(st_b)) st_b <- rep(1L, length(idx_b))
  stratum <- integer(n)
  stratum[idx_a] <- st_a
  stratum[idx_b] <- st_b + max(st_a)
  attr(x, "bt_stratum") <- stratum
  dm_a <- attr(plan_a$x, "bt_direct_mask", exact = TRUE)
  if (is.null(dm_a)) dm_a <- rep(isTRUE(attr(plan_a$x, "bt_direct_only", exact = TRUE)), length(idx_a))
  dm_b <- attr(plan_b$x, "bt_direct_mask", exact = TRUE)
  if (is.null(dm_b)) dm_b <- rep(isTRUE(attr(plan_b$x, "bt_direct_only", exact = TRUE)), length(idx_b))
  dm <- logical(n)
  dm[idx_a] <- dm_a
  dm[idx_b] <- dm_b
  if (all(dm)) {
    attr(x, "bt_direct_only") <- TRUE
  } else if (any(dm)) {
    attr(x, "bt_direct_mask") <- dm
  }
  lower <- numeric(n)
  lower[idx_a] <- rep_len(plan_a$lower, length(idx_a))
  lower[idx_b] <- rep_len(plan_b$lower, length(idx_b))
  upper <- numeric(n)
  upper[idx_a] <- rep_len(plan_a$upper, length(idx_a))
  upper[idx_b] <- rep_len(plan_b$upper, length(idx_b))
  gaussian <- matrix(NA_real_, n, 2L)
  if (!is.null(plan_a$gaussian)) gaussian[idx_a, ] <- plan_a$gaussian
  if (!is.null(plan_b$gaussian)) gaussian[idx_b, ] <- plan_b$gaussian
  if (all(is.na(gaussian))) gaussian <- NULL

  na_cols <- if (!is.null(plan_a$nuisance)) ncol(plan_a$nuisance) else 0L
  nb_cols <- if (!is.null(plan_b$nuisance)) ncol(plan_b$nuisance) else 0L
  nuisance <- if (na_cols + nb_cols > 0L) {
    mat <- matrix(0, n, na_cols + nb_cols)
    if (na_cols > 0L) mat[idx_a, seq_len(na_cols)] <- plan_a$nuisance
    if (nb_cols > 0L) mat[idx_b, seq.int(na_cols + 1L, na_cols + nb_cols)] <- plan_b$nuisance
    mat
  } else NULL

  map_a <- integer(n); map_a[idx_a] <- seq_along(idx_a)
  map_b <- integer(n); map_b[idx_b] <- seq_along(idx_b)
  log_kernel <- if (!is.null(plan_a$log_kernel) || !is.null(plan_b$log_kernel)) {
    function(i, val) {
      out <- rep(-Inf, length(i))
      in_a <- map_a[i] > 0L
      if (any(in_a)) out[in_a] <- plan_a$log_kernel(map_a[i[in_a]], val[in_a])
      in_b <- !in_a
      if (any(in_b)) out[in_b] <- plan_b$log_kernel(map_b[i[in_b]], val[in_b])
      out
    }
  } else NULL

  ts_a <- isTRUE(plan_a$two_sided_zero)
  ts_b <- isTRUE(plan_b$two_sided_zero)
  two_sided <- ts_a || ts_b
  inverse <- if (!is.null(plan_a$inverse) || !is.null(plan_b$inverse) || (ts_a != ts_b)) {
    function(i, t_vec) {
      m <- length(i)
      val <- numeric(m)
      lj <- numeric(m)
      lk <- rep(NA_real_, m)
      ld <- rep(NA_real_, m)
      qerr <- 0
      in_a <- map_a[i] > 0L
      if (any(in_a)) {
        ta <- if (two_sided && !ts_a && !is.null(at_zero)) rep(at_zero, sum(in_a)) else t_vec[in_a]
        if (is.null(plan_a$inverse)) {
          val[in_a] <- ta
          lj[in_a] <- 0
        } else {
          ra <- plan_a$inverse(map_a[i[in_a]], ta)
          val[in_a] <- ra$value
          lj[in_a] <- ra$log_jacobian
          if (!is.null(ra$log_kernel)) lk[in_a] <- ra$log_kernel
          if (!is.null(ra$log_density)) ld[in_a] <- ra$log_density
          if (!is.null(ra$quadrature_error)) qerr <- max(qerr, ra$quadrature_error, na.rm = TRUE)
        }
      }
      in_b <- !in_a
      if (any(in_b)) {
        tb <- if (two_sided && !ts_b && !is.null(at_zero)) rep(at_zero, sum(in_b)) else t_vec[in_b]
        if (is.null(plan_b$inverse)) {
          val[in_b] <- tb
          lj[in_b] <- 0
        } else {
          rb <- plan_b$inverse(map_b[i[in_b]], tb)
          val[in_b] <- rb$value
          lj[in_b] <- rb$log_jacobian
          if (!is.null(rb$log_kernel)) lk[in_b] <- rb$log_kernel
          if (!is.null(rb$log_density)) ld[in_b] <- rb$log_density
          if (!is.null(rb$quadrature_error)) qerr <- max(qerr, rb$quadrature_error, na.rm = TRUE)
        }
      }
      list(value = val, log_jacobian = lj,
           log_kernel = if (any(!is.na(lk))) lk else NULL,
           log_density = if (any(!is.na(ld))) ld else NULL,
           quadrature_error = qerr)
    }
  } else NULL

  disp <- NULL
  if (!is.null(plan_a$display) || !is.null(plan_b$display)) {
    disp <- numeric(n)
    disp[idx_a] <- if (!is.null(plan_a$display)) plan_a$display else as.numeric(plan_a$x)
    disp[idx_b] <- if (!is.null(plan_b$display)) plan_b$display else as.numeric(plan_b$x)
  }
  list(x = x, log_kernel = log_kernel, gaussian = gaussian, lower = lower, upper = upper,
       nuisance = nuisance, inverse = inverse, display = disp,
       log_link = isTRUE(plan_a$log_link) || isTRUE(plan_b$log_link),
       two_sided_zero = two_sided)
}

.merge_plan_list <- function(plans, idx_list, n, at_zero = NULL) {
  if (length(plans) == 1L) return(plans[[1L]])
  plan_acc <- plans[[1L]]
  idx_acc <- idx_list[[1L]]
  for (k in 2L:length(plans)) {
    ix <- idx_list[[k]]
    comb <- sort(c(idx_acc, ix))
    plan_acc <- .merge_ordinate_plans(plan_acc, match(idx_acc, comb),
                                      plans[[k]], match(ix, comb),
                                      length(comb), at_zero = at_zero)
    idx_acc <- comb
  }
  plan_acc
}

.ordered_share_chart_plan <- function(a, unit, c_vec, alpha, offset_vec, rows, method,
                                      mode = c("zero", "fixed_total"), c_eff_mat = NULL) {
  mode <- match.arg(mode)
  n <- length(rows)
  draws <- a$draws[rows, , drop = FALSE]
  n_k <- length(unit$ids)
  use_c_eff <- !is.null(c_eff_mat)
  if (use_c_eff) {
    c_ref <- c_eff_mat[1L, ]
    c_min <- min(c_ref)
    I0 <- which(c_ref == c_min)
    I1 <- which(c_ref > c_min)
  } else if (mode == "zero") {
    vals <- sort(unique(c_vec))
    onesign_zero <- (0 %in% vals) && (all(vals >= 0) || all(vals <= 0)) && length(vals) >= 2L
    if (!onesign_zero) {
      .density_stop("Ordered zero share chart requires a one-signed contrast touching zero.", kind = "method")
    }
    I1 <- which(c_vec != 0)
    I0 <- which(c_vec == 0)
  } else {
    c_min <- min(c_vec)
    I0 <- which(c_vec == c_min)
    I1 <- which(c_vec > c_min)
  }
  A <- sum(alpha[I1])
  B <- sum(alpha[I0])
  split_units <- Filter(function(u) u$law$distribution == "ordered" && identical(u$split, unit$split),
                        a$fit$model$structured$units)
  if (any(vapply(split_units, function(u) length(u$component) > 0L, logical(1)))) {
    .density_stop("Ordered component-scale share chart is unsupported.", kind = "method")
  }
  w_cur_mat <- .ordered_unit_shares(draws, unit)
  u_cur <- rowSums(w_cur_mat[, I1, drop = FALSE])
  q_cur <- pmin(1 - 1e-15, pmax(1e-15, stats::pbeta(u_cur, A, B)))
  T_foc <- if (use_c_eff) rep(1, n) else draws[, unit$total]
  loc_all <- .location(a)[rows, , drop = FALSE]
  tau_all <- .tau_draws(a)[rows, , drop = FALSE]
  X_loc <- a$design$matrix
  X_sc <- if (!is.null(a$scale)) a$scale$matrix else NULL
  w0_mat <- w1_mat <- matrix(0, n, n_k)
  for (k in seq_len(n)) {
    rel <- .ordered_subset_rel_shares(draws[k, , drop = FALSE], unit, I1, I0, alpha)
    w1_mat[k, I1] <- rel$v1
    w0_mat[k, I0] <- rel$v0
  }
  if (use_c_eff) {
    d0_vec <- rowSums(w0_mat * c_eff_mat)
    a_vec <- rowSums((w1_mat - w0_mat) * c_eff_mat)
  } else {
    d0_vec <- as.numeric(w0_mat %*% c_vec)
    a_vec <- as.numeric((w1_mat - w0_mat) %*% c_vec)
  }
  eval_at_u <- function(idx, u_vec) {
    m <- length(idx)
    eta_mat <- loc_all[idx, , drop = FALSE]
    sc_log <- matrix(0, m, ncol(tau_all))
    has_sc <- FALSE
    w_new <- (1 - u_vec) * w0_mat[idx, , drop = FALSE] + u_vec * w1_mat[idx, , drop = FALSE]
    dw <- w_new - w_cur_mat[idx, , drop = FALSE]
    for (u2 in split_units) {
      T2 <- draws[idx, u2$total]
      if (!isTRUE(u2$scale_component)) {
        eta_mat <- eta_mat + (T2 * dw) %*% t(X_loc[, u2$ids, drop = FALSE])
      } else {
        has_sc <- TRUE
        sc_log <- sc_log + (T2 * dw) %*% t(X_sc[, u2$ids, drop = FALSE])
      }
    }
    tau_mat <- tau_all[idx, , drop = FALSE]
    if (has_sc) tau_mat <- tau_mat * exp(sc_log)
    .conditional_loglik(a, rows[idx], eta_mat, tau_mat)
  }
  log_kernel <- function(i, q_vec) {
    u_vec <- stats::qbeta(pmin(1, pmax(0, q_vec)), A, B)
    eval_at_u(i, u_vec)
  }
  two_sided_zero <- FALSE
  if (mode == "zero") {
    law_T <- unit$law$total
    has_pos <- law_T$upper > 0
    has_neg <- law_T$lower < 0
    two_sided_zero <- isTRUE(has_pos && has_neg)
    a_sign <- sign(a_vec[1L])
    fixed_dir <- if (!two_sided_zero) {
      if ((a_sign > 0 && has_pos) || (a_sign < 0 && has_neg)) 1 else -1
    } else 0
    inverse <- function(i, t_vec) {
      m <- length(i)
      ti <- T_foc[i]
      ai <- a_vec[i]
      if (two_sided_zero) {
        dir <- t_vec[1L]
        if (dir == 0) {
          ok <- is.finite(ti) & abs(ti) > 0 & is.finite(ai) & abs(ai) > 0
          lj_shift <- log(0.5)
        } else {
          ok <- is.finite(ti) & is.finite(ai) & (dir * ai * ti > 0)
          lj_shift <- 0
        }
      } else {
        off_i <- offset_vec[i]
        if (any(abs(t_vec - off_i) > 1e-14 * pmax(1, abs(off_i)))) {
          .density_stop("Ordered share chart only evaluates the zero boundary.", kind = "method")
        }
        ok <- is.finite(ti) & is.finite(ai) & (fixed_dir * ai * ti > 0)
        lj_shift <- 0
      }
      lj <- rep(-Inf, m)
      lk <- rep(-Inf, m)
      if (any(ok)) {
        lj[ok] <- lj_shift + log(B) - log(abs(ai[ok])) - log(abs(ti[ok]))
        lk[ok] <- eval_at_u(i[ok], numeric(sum(ok)))
      }
      list(value = numeric(m), log_jacobian = lj, log_kernel = lk)
    }
  } else {
    inverse <- function(i, t_vec) {
      m <- length(i)
      ti <- T_foc[i]
      off_i <- offset_vec[i]
      d0_i <- d0_vec[i]
      a_i <- a_vec[i]
      lj <- rep(-Inf, m)
      lk <- rep(-Inf, m)
      q_val <- numeric(m)
      ok_t <- is.finite(ti) & abs(ti) > 0 & is.finite(a_i) & abs(a_i) > 0
      if (any(ok_t)) {
        u_star <- ((t_vec[ok_t] - off_i[ok_t]) / ti[ok_t] - d0_i[ok_t]) / a_i[ok_t]
        in_sup <- is.finite(u_star) & u_star >= 0 & u_star <= 1
        if (any(in_sup)) {
          idx_rel <- which(ok_t)[in_sup]
          u_in <- u_star[in_sup]
          ld_u <- stats::dbeta(u_in, A, B, log = TRUE)
          if (any(ld_u == Inf)) {
            .density_stop("The ordered share density is infinite at this boundary.", kind = "method")
          }
          ok_d <- is.finite(ld_u)
          if (any(ok_d)) {
            idx_ok <- idx_rel[ok_d]
            u_ok <- u_in[ok_d]
            q_val[idx_ok] <- stats::pbeta(u_ok, A, B)
            lj[idx_ok] <- ld_u[ok_d] - log(abs(a_i[idx_ok])) - log(abs(ti[idx_ok]))
            lk[idx_ok] <- eval_at_u(i[idx_ok], u_ok)
          }
        }
      }
      list(value = q_val, log_jacobian = lj, log_kernel = lk)
    }
  }
  nuisance <- NULL
  if (method == "IWMDE") {
    model <- a$fit$model
    drop_ids <- unique(c(unlist(lapply(split_units, `[[`, "ids"), use.names = FALSE),
                         unit$shares, unit$logits))
    stable <- setdiff(names(model$priors), drop_ids)
    stable <- intersect(c(stable, vapply(split_units, `[[`, "", "total")), colnames(a$draws))
    nuisance <- draws[, stable, drop = FALSE]
    if (stats::sd(a_vec) > 0) {
      nuisance <- cbind(nuisance, ordered_rel_slope = a_vec)
    }
  }
  list(x = q_cur, log_kernel = log_kernel, gaussian = NULL,
       lower = rep(0, n), upper = rep(1, n), nuisance = nuisance,
       inverse = inverse, display = offset_vec + T_foc * (d0_vec + a_vec * u_cur),
       log_link = FALSE, two_sided_zero = two_sided_zero)
}

# Partition evaluation coordinates `at` into disjoint chart groups so zero boundaries,
# lower endpoints, upper endpoints, and interior points are each evaluated on their
# exact chart without cross-contamination, using exact compensated binary64 residuals.
.ordered_special_point_groups <- function(a, weights, rows, at) {
  if (length(at) <= 1L || !length(rows)) return(NULL)
  model <- a$fit$model
  ord_info <- .ordered_contrast_info(model, weights)
  if (is.null(ord_info)) return(NULL)
  n <- length(rows)
  sc_chart <- if (length(ord_info$scalar_w)) {
    BayesTools::bt_linear_coordinates(model, ord_info$scalar_w)
  } else {
    list(weights = numeric(0), groups = character(0), priors = list(), nulls = list())
  }
  has_mv_sc <- rep(FALSE, n)
  if (length(sc_chart$weights)) {
    for (sid in names(sc_chart$weights)) {
      rl_s <- .coordinate_row_laws(a, rows, sid, sc_chart$groups[[sid]],
                                   sc_chart$priors[[sid]], sc_chart$nulls[[sid]])
      has_mv_sc <- has_mv_sc | rl_s$moving
    }
  }
  pt_idx <- which(!has_mv_sc)
  if (!length(pt_idx)) return(NULL)
  pt_rows <- rows[pt_idx]
  sc_w <- unname(sc_chart$weights)
  sc_mat <- if (length(sc_w)) {
    a$draws[pt_rows, names(sc_chart$weights), drop = FALSE]
  } else matrix(numeric(0), length(pt_rows), 0L)
  sc_grp <- .group_deterministic_scalars(sc_mat)
  uniq_sc_rows <- vapply(unique(sc_grp), function(g) match(g, sc_grp), integer(1))
  uniq_sc_x <- lapply(uniq_sc_rows, function(ri) if (length(sc_w)) as.numeric(sc_mat[ri, ]) else numeric(0))

  special_specs <- list()
  add_zero_specs <- function() {
    for (sx in uniq_sc_x) special_specs[[length(special_specs) + 1L]] <<- list(kind = "zero", sc_x = sx)
  }
  add_end_specs <- function(s_end, t_end) {
    for (sx in uniq_sc_x) special_specs[[length(special_specs) + 1L]] <<- list(kind = "end", sc_x = sx, s_end = s_end, t_end = t_end)
  }

  for (entry in ord_info$rand_units) {
    u_e <- entry$unit
    l_on <- u_e$law$total
    l_off <- if (u_e$ids[1L] %in% names(model$nulls)) model$nulls[[u_e$ids[1L]]] else NULL
    rl_t <- .coordinate_row_laws(a, pt_rows, u_e$total, u_e$term, l_on, l_off)
    mv_laws <- Filter(function(lw) !identical(lw$distribution, "point"), rl_t$laws)
    if (!length(mv_laws)) next
    vals <- sort(unique(entry$c_vec))
    onesign_zero <- (0 %in% vals) && (all(vals >= 0) || all(vals <= 0)) && length(vals) >= 2L
    for (law_T in mv_laws) {
      regime <- .ordered_law_zero_regime(law_T)
      if (onesign_zero) {
        A <- sum(entry$alpha[entry$c_vec != 0])
        if ((A > 1 + 1e-12) || (abs(A - 1) <= 1e-12 && identical(regime, "gt1"))) {
          add_zero_specs()
        }
      } else if (min(vals) < 0 && max(vals) > 0 && identical(regime, "gt1")) {
        add_zero_specs()
      }
      if (length(vals) == 2L && length(ord_info$rand_units) == 1L) {
        corners <- .ordered_2val_endpoint_corners(vals, entry$alpha, entry$c_vec, law_T)
        for (cs in corners) {
          if (!cs$inf) add_end_specs(cs$s_end, cs$t_end)
        }
      } else if (length(vals) == 3L && length(ord_info$rand_units) == 1L) {
        corners <- .ordered_3val_endpoint_corners(vals, entry$alpha, entry$c_vec, law_T)
        for (cs in corners) {
          if (!cs$inf) add_end_specs(cs$s_end, cs$t_end)
        }
      }
    }
  }
  if (length(ord_info$rand_units) >= 2L &&
      length(unique(vapply(ord_info$rand_units, function(e) e$unit$split, ""))) == 1L) {
    c_mat <- do.call(rbind, lapply(ord_info$rand_units, `[[`, "c_vec"))
    I0 <- which(colSums(c_mat != 0) == 0L)
    I1 <- which(colSums(c_mat != 0) > 0L)
    alpha0 <- ord_info$rand_units[[1L]]$alpha
    if (length(I0) >= 1L && length(I1) >= 1L && sum(alpha0[I1]) > 1 + 1e-12) {
      add_zero_specs()
    }
  }
  if (!length(special_specs)) return(NULL)
  groups <- list()
  used <- rep(FALSE, length(at))
  for (sp in special_specs) {
    rem_i <- which(!used)
    if (!length(rem_i)) break
    hit <- vapply(rem_i, function(j) {
      if (sp$kind == "zero") {
        .exact_offset_residual(sc_w, sp$sc_x, at[j]) == 0
      } else {
        .exact_endpoint_residual(sc_w, sp$sc_x, sp$s_end, sp$t_end, at[j]) == 0
      }
    }, logical(1))
    ix <- rem_i[hit]
    if (length(ix)) {
      groups[[length(groups) + 1L]] <- ix
      used[ix] <- TRUE
    }
  }
  rem <- which(!used)
  if (length(rem)) groups[[length(groups) + 1L]] <- rem
  if (length(groups) <= 1L) return(NULL)
  list(groups = groups, bulk_group = if (length(rem)) length(groups) else 1L)
}

.ordinate_plan <- function(a, weights, rows, method, at = NULL) {
  .density_check_family(a, method)
  model <- a$fit$model
  ord_info <- .ordered_contrast_info(model, weights)
  n <- length(rows)
  at_z <- if (!is.null(at) && length(at) == 1L) at[1L] else NULL
  W_row <- NULL
  extra_nuisance_ids <- character()
  if (!is.null(ord_info)) {
    sc_chart <- if (length(ord_info$scalar_w)) {
      BayesTools::bt_linear_coordinates(model, ord_info$scalar_w)
    } else {
      list(weights = numeric(0), groups = character(0), priors = list(), nulls = list(),
           ordered = list(), scale_ids = character(0), multipliers = numeric(0),
           null_scale_ids = character(0), null_multipliers = numeric(0))
    }
    # Determine per-row whether ANY scalar coordinate is in a non-point branch,
    # resolving bt_mixture components through a$fit$choices.
    has_mv_sc <- rep(FALSE, n)
    if (length(sc_chart$weights)) {
      for (sid in names(sc_chart$weights)) {
        rl_s <- .coordinate_row_laws(a, rows, sid, sc_chart$groups[[sid]],
                                     sc_chart$priors[[sid]], sc_chart$nulls[[sid]])
        has_mv_sc <- has_mv_sc | rl_s$moving
      }
    }
    # Mixed BMA branch: merge moving-scalar rows and ordered-only rows in ONE
    # bt_ordinate() call so combined MCSE, ESS, active_mass, ids, and budget are exact.
    if (any(has_mv_sc) && any(!has_mv_sc)) {
      idx_gn <- which(has_mv_sc)
      idx_ord <- which(!has_mv_sc)
      plan_gn <- .ordinate_plan(a, weights, rows[idx_gn], method, at = at)
      plan_ord <- .ordinate_plan(a, weights, rows[idx_ord], method, at = at)
      return(.merge_ordinate_plans(plan_gn, idx_gn, plan_ord, idx_ord, n, at_zero = at_z))
    }
    sc_all_point <- !any(has_mv_sc)

    if (sc_all_point) {
      sc_w <- unname(sc_chart$weights)
      sc_mat <- if (length(sc_w)) {
        a$draws[rows, names(sc_chart$weights), drop = FALSE]
      } else matrix(numeric(0), n, 0L)
      # Partition distinct deterministic scalar realizations so each branch evaluates
      # its exact compensated residual cleanly.
      off_grp <- .group_deterministic_scalars(sc_mat)
      u_off <- unique(off_grp)
      if (length(u_off) > 1L) {
        idx_list <- lapply(u_off, function(g) which(off_grp == g))
        plans <- lapply(idx_list, function(ix) .ordinate_plan(a, weights, rows[ix], method, at = at))
        return(.merge_plan_list(plans, idx_list, n, at_zero = at_z))
      }
      sc_x <- if (length(sc_w)) as.numeric(sc_mat[1L, ]) else numeric(0)
      offset_vec <- if (length(sc_w)) {
        rep(.density_exact_sum_prods(sc_w, sc_x), n)
      } else numeric(n)
      res_at <- if (!is.null(at) && length(at) > 0L) {
        vapply(at, function(tv) .exact_offset_residual(sc_w, sc_x, tv), numeric(1))
      } else numeric(0)

      # For multi-unit contrasts, partition by structurally active ordered units
      # (dropping units gated off at point zero so each branch gets its exact geometry).
      if (length(ord_info$rand_units) >= 2L) {
        entries <- ord_info$rand_units
        draws_sub <- a$draws[rows, , drop = FALSE]
        foc_totals <- vapply(entries, function(e) e$unit$total, "")
        moving_w <- matrix(FALSE, n, length(entries))
        T_mat <- matrix(0, n, length(entries))
        for (ei in seq_along(entries)) {
          u_e <- entries[[ei]]$unit
          l_on <- u_e$law$total
          l_off <- if (u_e$ids[1L] %in% names(model$nulls)) model$nulls[[u_e$ids[1L]]] else NULL
          moving_w[, ei] <- .coordinate_row_laws(a, rows, u_e$total, u_e$term, l_on, l_off)$moving
          T_mat[, ei] <- draws_sub[, foc_totals[ei]]
        }
        active_e <- moving_w | (T_mat != 0)
        pat_keys <- apply(active_e, 1L, function(v) paste(which(v), collapse = ","))
        u_pat <- unique(pat_keys)
        make_sub_weights <- function(active_idx) {
          parts <- c(
            list(ord_info$scalar_w),
            lapply(entries[active_idx], function(e) {
              nz <- e$c_vec != 0
              setNames(e$c_vec[nz], e$unit$ids[nz])
            })
          )
          w_out <- unlist(parts, use.names = TRUE)
          w_out[w_out != 0]
        }
        if (length(u_pat) > 1L) {
          idx_list <- lapply(u_pat, function(pk) which(pat_keys == pk))
          plans <- lapply(seq_along(u_pat), function(j) {
            ix <- idx_list[[j]]
            a_idx <- which(active_e[ix[1L], ])
            if (!length(a_idx)) .density_stop("Invalid continuous projection.")
            w_sub <- if (length(a_idx) < length(entries)) make_sub_weights(a_idx) else weights
            .ordinate_plan(a, w_sub, rows[ix], method, at = at)
          })
          return(.merge_plan_list(plans, idx_list, n, at_zero = at_z))
        }
        a_idx <- which(active_e[1L, ])
        if (length(a_idx) > 0L && length(a_idx) < length(entries)) {
          return(.ordinate_plan(a, make_sub_weights(a_idx), rows, method, at = at))
        }
      }
    }

    # Multi-unit contrast on ONE shared simplex with no moving scalars:
    # handles (1) shared fixed totals (P2.7), (2) proportional/nonproportional
    # common zero-allocation rows I0 with A > 1 (P1.2B / P1.1B).
    if (length(ord_info$rand_units) >= 2L && sc_all_point &&
        length(unique(vapply(ord_info$rand_units, function(e) e$unit$split, ""))) == 1L) {
      entries <- ord_info$rand_units
      unit0 <- entries[[1L]]$unit
      alpha <- entries[[1L]]$alpha
      draws_sub <- a$draws[rows, , drop = FALSE]
      foc_totals <- vapply(entries, function(e) e$unit$total, "")

      # Per-row check whether any focal ordered total is moving.
      moving_w <- matrix(FALSE, n, length(entries))
      for (ei in seq_along(entries)) {
        u_e <- entries[[ei]]$unit
        l_on <- u_e$law$total
        l_off <- if (u_e$ids[1L] %in% names(model$nulls)) model$nulls[[u_e$ids[1L]]] else NULL
        moving_w[, ei] <- .coordinate_row_laws(a, rows, u_e$total, u_e$term, l_on, l_off)$moving
      }
      has_mv_t <- rowSums(moving_w) > 0L
      if (any(has_mv_t) && any(!has_mv_t)) {
        idx_mv <- which(has_mv_t)
        idx_fx <- which(!has_mv_t)
        return(.merge_ordinate_plans(
          .ordinate_plan(a, weights, rows[idx_mv], method, at = at), idx_mv,
          .ordinate_plan(a, weights, rows[idx_fx], method, at = at), idx_fx, n, at_zero = at_z
        ))
      }
      if (!any(has_mv_t)) {
        # All active focal ordered totals are fixed on these rows: collapse into c_eff_mat.
        c_eff_mat <- matrix(0, n, length(unit0$ids))
        for (ei in seq_along(entries)) {
          c_eff_mat <- c_eff_mat + outer(draws_sub[, foc_totals[ei]], entries[[ei]]$c_vec)
        }
        # Group rows by their minimum-index set I0 if multiple fixed gate patterns occur.
        i0_keys <- apply(c_eff_mat, 1L, function(v) paste(which(v == min(v)), collapse = ","))
        u_keys <- unique(i0_keys)
        if (length(u_keys) == 1L) {
          return(.ordered_share_chart_plan(a, unit0, entries[[1L]]$c_vec, alpha, offset_vec,
                                           rows, method, mode = "fixed_total", c_eff_mat = c_eff_mat))
        }
        idx_list <- lapply(u_keys, function(uk) which(i0_keys == uk))
        plans <- lapply(idx_list, function(ix) {
          .ordered_share_chart_plan(a, unit0, entries[[1L]]$c_vec, alpha, offset_vec[ix],
                                     rows[ix], method, mode = "fixed_total",
                                     c_eff_mat = c_eff_mat[ix, , drop = FALSE])
        })
        return(.merge_plan_list(plans, idx_list, n, at_zero = at_z))
      }

      # Moving totals on one shared simplex: detect common zero-allocation coordinates I0.
      c_mat <- do.call(rbind, lapply(entries, `[[`, "c_vec"))
      I0 <- which(colSums(c_mat != 0) == 0L)
      I1 <- which(colSums(c_mat != 0) > 0L)
      A <- if (length(I1)) sum(alpha[I1]) else 0
      B <- if (length(I0)) sum(alpha[I0]) else 0
      has_common_zero_gt1 <- length(I0) >= 1L && length(I1) >= 1L && A > 1 + 1e-12
      all_at_zero <- has_common_zero_gt1 && length(res_at) > 0L && all(res_at == 0)

      # Direct 2D (W, U) zero plan when all requested points are at the zero boundary
      # (covers both proportional and nonproportional contrasts cleanly for qCMDE and IWMDE).
      if (all_at_zero) {
        disp_v <- offset_vec
        for (ei in seq_along(entries)) {
          disp_v <- disp_v + draws_sub[, foc_totals[ei]] * .ordered_unit_proj(draws_sub, unit0, entries[[ei]]$c_vec)$s
        }
        x_direct <- disp_v
        attr(x_direct, "bt_direct_only") <- TRUE
        inverse_wu <- function(i, t_vec) {
          m <- length(i)
          res <- .ordered_joint_wu_zero_eval(a, rows[i], entries, alpha, I1, I0, A, B)
          list(value = numeric(m), log_jacobian = numeric(m),
               log_density = res$log_density, quadrature_error = res$quadrature_error)
        }
        return(list(x = x_direct, log_kernel = NULL, gaussian = cbind(rep(0, n), rep(1, n)),
                    lower = rep(-Inf, n), upper = rep(Inf, n), nuisance = NULL,
                    inverse = inverse_wu, display = disp_v,
                    log_link = FALSE, two_sided_zero = FALSE))
      }

      # Check proportional case for interior + zero mixed grids.
      base_c <- entries[[1L]]$c_vec
      nz_b <- which(base_c != 0)
      scales <- numeric(length(entries)); scales[1L] <- 1
      prop_ok <- length(nz_b) > 0L
      if (prop_ok) {
        for (ei in 2L:length(entries)) {
          cv <- entries[[ei]]$c_vec; nz <- which(cv != 0)
          if (!identical(nz, nz_b)) { prop_ok <- FALSE; break }
          rat <- cv[nz] / base_c[nz]; r0 <- rat[1L]
          if (max(abs(rat - r0)) > 1e-12 * max(1, abs(r0))) { prop_ok <- FALSE; break }
          scales[ei] <- r0
        }
      }
      if (prop_ok) {
        vals <- sort(unique(base_c))
        weights_W <- unlist(lapply(seq_along(entries), function(k) {
          setNames(rep(scales[k], length(entries[[k]]$unit$ids)), entries[[k]]$unit$ids)
        }))
        base_plan <- .ordinate_plan(a, weights_W, rows, method)
        if (method == "IWMDE") {
          sh_ids <- if (!is.null(unit0$logits) && all(unit0$logits %in% colnames(a$draws))) {
            unit0$logits
          } else unit0$shares[-length(unit0$shares)]
          sh_ids <- setdiff(intersect(sh_ids, colnames(a$draws)), colnames(base_plan$nuisance))
          if (length(sh_ids)) base_plan$nuisance <- cbind(base_plan$nuisance, draws_sub[, sh_ids, drop = FALSE])
        }
        proj <- .ordered_unit_proj(draws_sub, unit0, base_c)
        W_cur <- as.numeric(draws_sub[, foc_totals, drop = FALSE] %*% scales)
        base_plan$display <- offset_vec + W_cur * proj$s
        base_plan$inverse <- function(i, t_vec) {
          m <- length(i)
          val <- numeric(m); lj <- rep(-Inf, m); ld <- rep(NA_real_, m); qerr <- 0
          diff_i <- vapply(t_vec, function(tv) .exact_offset_residual(sc_w, sc_x, tv), numeric(1))
          is_zero <- diff_i == 0
          if (any(is_zero)) {
            if (has_common_zero_gt1) {
              idx_z <- which(is_zero)
              res_z <- .ordered_joint_wu_zero_eval(a, rows[i[idx_z]], entries, alpha, I1, I0, A, B)
              lj[idx_z] <- 0
              ld[idx_z] <- res_z$log_density
              qerr <- max(qerr, res_z$quadrature_error, na.rm = TRUE)
            } else if (min(vals) > 0 || max(vals) < 0) {
              s_z <- proj$s[i[is_zero]]; ls_z <- proj$log_abs_s[i[is_zero]]
              ok_z <- is.finite(ls_z) & s_z != 0
              if (any(ok_z)) {
                idx_z <- which(is_zero)[ok_z]
                val[idx_z] <- 0; lj[idx_z] <- -ls_z[ok_z]
              }
            } else {
              .density_stop("The shared ordered contrast zero ordinate requires a bounded or regular share regime.", kind = "method")
            }
          }
          nz <- !is_zero
          if (any(nz)) {
            s_nz <- proj$s[i[nz]]; ls_nz <- proj$log_abs_s[i[nz]]
            ok_nz <- is.finite(ls_nz) & s_nz != 0
            if (any(ok_nz)) {
              idx_nz <- which(nz)[ok_nz]
              val[idx_nz] <- diff_i[idx_nz] / s_nz[ok_nz]; lj[idx_nz] <- -ls_nz[ok_nz]
            }
          }
          list(value = val, log_jacobian = lj,
               log_density = if (any(!is.na(ld))) ld else NULL,
               quadrature_error = qerr)
        }
        return(base_plan)
      }
    }

    if (length(ord_info$rand_units) == 1L && sc_all_point) {
      entry <- ord_info$rand_units[[1L]]
      unit <- entry$unit
      c_vec <- entry$c_vec
      alpha <- entry$alpha
      offset_const <- TRUE
      vals <- sort(unique(c_vec))
      l_on <- unit$law$total
      l_off <- if (unit$ids[1L] %in% names(model$nulls)) model$nulls[[unit$ids[1L]]] else NULL
      rl_t <- .coordinate_row_laws(a, rows, unit$total, unit$term, l_on, l_off)
      t_mv <- rl_t$moving
      if (!any(t_mv)) {
        return(.ordered_share_chart_plan(a, unit, c_vec, alpha, offset_vec, rows, method, mode = "fixed_total"))
      }
      if (any(t_mv) && any(!t_mv)) {
        idx_mv <- which(t_mv); idx_fx <- which(!t_mv)
        return(.merge_ordinate_plans(
          .ordinate_plan(a, weights, rows[idx_mv], method, at = at), idx_mv,
          .ordinate_plan(a, weights, rows[idx_fx], method, at = at), idx_fx, n, at_zero = at_z
        ))
      }
      u_lk <- unique(rl_t$law_key)
      if (length(u_lk) > 1L) {
        idx_list <- lapply(u_lk, function(lk) which(rl_t$law_key == lk))
        plans <- lapply(idx_list, function(ix) .ordinate_plan(a, weights, rows[ix], method, at = at))
        return(.merge_plan_list(plans, idx_list, n, at_zero = at_z))
      }
      law_T <- rl_t$laws[[u_lk[1L]]]
      onesign_zero <- (0 %in% vals) && (all(vals >= 0) || all(vals <= 0)) && length(vals) >= 2L
      mixed_beta <- length(vals) == 2L && vals[1L] < 0 && vals[2L] > 0
      mixed_multi <- length(vals) >= 3L && min(vals) < 0 && max(vals) > 0
      I1 <- which(c_vec != 0); I0 <- which(c_vec == 0)
      A <- if (onesign_zero) sum(alpha[I1]) else NA_real_
      B <- if (onesign_zero) sum(alpha[I0]) else NA_real_
      at_d <- length(res_at) > 0L && all(res_at == 0)

      # Refuse single-point targets within floating-point rounding of a genuine
      # zero singularity/boundary or finite endpoint/knot rather than snapping.
      if (!is.null(at) && length(at) == 1L && is.finite(at[1L]) &&
          length(res_at) == 1L && is.finite(res_at[1L])) {
        y_t1 <- res_at[1L]
        t_lo_v <- law_T$lower; t_hi_v <- law_T$upper
        t_sc_b <- max(abs(vals)) * max(abs(stats::median(a$draws[rows, unit$total], na.rm = TRUE)),
                                       if (is.finite(t_hi_v)) abs(t_hi_v) else 0,
                                       if (is.finite(t_lo_v)) abs(t_lo_v) else 0)
        if (!(t_sc_b > 0)) t_sc_b <- max(1, abs(vals))
        lap_loc <- if (identical(law_T$distribution, "laplace")) law_T$parameters$location else NA_real_
        lap_in <- is.finite(lap_loc) && lap_loc > t_lo_v && lap_loc < t_hi_v
        zero_in_t <- (t_lo_v <= 0 && t_hi_v >= 0)
        zero_in_w <- (min(vals) <= 0 && max(vals) >= 0)
        has_zero_crit <- (t_lo_v == 0) || (t_hi_v == 0) || any(vals == 0) ||
          (zero_in_t && zero_in_w) ||
          (lap_in && lap_loc == 0)
        near_fp <- has_zero_crit && y_t1 != 0 && abs(y_t1) <= 1e-12 * t_sc_b
        if (!near_fp) {
          t_ends <- unique(c(
            if (is.finite(t_lo_v) && t_lo_v != 0) t_lo_v,
            if (is.finite(t_hi_v) && t_hi_v != 0) t_hi_v,
            if (lap_in && lap_loc != 0) lap_loc
          ))
          for (te in t_ends) {
            for (vv in vals[vals != 0]) {
              d_kp <- abs(.exact_endpoint_residual(sc_w, sc_x, vv, te, at[1L]))
              if (d_kp > 0 && d_kp <= 1e-12 * max(abs(te * vv), t_sc_b)) {
                near_fp <- TRUE
                break
              }
            }
            if (near_fp) break
          }
        }
        if (near_fp) {
          .density_stop(
            "The requested ordered-contrast ordinate lies within floating-point rounding of a support boundary or interior knot. Evaluate the exact boundary or a distinct interior point.",
            kind = "ordinate"
          )
        }
      }

      # Exact outer support boundary check for single-point evaluation: strictly exterior
      # targets yield exact zero density (matching BayesTools' exact binary64 residuals).
      if (!is.null(at) && length(at) == 1L && is.finite(at[1L])) {
        s_min_v <- vals[1L]; s_max_v <- vals[length(vals)]
        t_lo_v <- law_T$lower; t_hi_v <- law_T$upper
        pb_fn <- function(tb, sb) if (tb == 0 || sb == 0) 0 else tb * sb
        cp_v <- c(pb_fn(t_lo_v, s_min_v), pb_fn(t_lo_v, s_max_v),
                  pb_fn(t_hi_v, s_min_v), pb_fn(t_hi_v, s_max_v))
        y_min_v <- min(cp_v); y_max_v <- max(cp_v)
        c_pairs <- list(c(t_lo_v, s_min_v), c(t_lo_v, s_max_v),
                        c(t_hi_v, s_min_v), c(t_hi_v, s_max_v))
        out_hi <- is.finite(y_max_v) && (if (y_max_v == 0) {
          res_at[1L] > 0
        } else {
          any(vapply(c_pairs, function(cp) {
            is.finite(cp[1L]) && cp[1L] != 0 && cp[2L] != 0 &&
              abs(cp[1L] * cp[2L] - y_max_v) <= 1e-14 * max(1, abs(y_max_v)) &&
              .exact_endpoint_residual(sc_w, sc_x, cp[2L], cp[1L], at[1L]) > 0
          }, logical(1)))
        })
        out_lo <- is.finite(y_min_v) && (if (y_min_v == 0) {
          res_at[1L] < 0
        } else {
          any(vapply(c_pairs, function(cp) {
            is.finite(cp[1L]) && cp[1L] != 0 && cp[2L] != 0 &&
              abs(cp[1L] * cp[2L] - y_min_v) <= 1e-14 * max(1, abs(y_min_v)) &&
              .exact_endpoint_residual(sc_w, sc_x, cp[2L], cp[1L], at[1L]) < 0
          }, logical(1)))
        })
        if (out_hi || out_lo) {
          draws_sub <- a$draws[rows, , drop = FALSE]
          disp_v <- offset_vec + draws_sub[, unit$total] * .ordered_unit_proj(draws_sub, unit, c_vec)$s
          x_direct <- disp_v; attr(x_direct, "bt_direct_only") <- TRUE
          return(list(x = x_direct, log_kernel = NULL, gaussian = cbind(rep(0, n), rep(1, n)),
                      lower = rep(-Inf, n), upper = rep(Inf, n), nuisance = NULL,
                      inverse = function(i, t_vec) {
                        list(value = numeric(length(i)), log_jacobian = numeric(length(i)),
                             log_density = rep(-Inf, length(i)), quadrature_error = 0)
                      },
                      display = disp_v, log_link = FALSE, two_sided_zero = FALSE))
        }
      }

      # Bounded 2-value product endpoints (scaled, affine, or mixed-sign): exact joint (T, U) corner limit.
      # Note: strictly exterior single-point targets have already returned -Inf above, so any
      # remaining corner with |residual| <= 1e-14 * scale is either exact or float64-collapsed inside.
      if (length(vals) == 2L && !is.null(at) && length(at) > 0L) {
        corners <- .ordered_2val_endpoint_corners(vals, alpha, c_vec, law_T)
        if (length(corners)) {
          single_at <- length(at) == 1L
          hit_c <- Filter(function(cs) {
            all(vapply(at, function(tv) .exact_endpoint_residual(sc_w, sc_x, cs$s_end, cs$t_end, tv) == 0, logical(1)))
          }, corners)
          if (length(hit_c)) {
            if (any(vapply(hit_c, function(cs) isTRUE(cs$inf), logical(1)))) {
              .density_stop("The ordered product endpoint ordinate is infinite.", kind = "method")
            }
            return(.ordered_joint_tu_plan(a, unit, c_vec, alpha, offset_vec, rows, method,
                                          mode = "endpoint", end_corners = hit_c, law_T = law_T))
          }
        }
      }

      # Bounded 3-value product endpoints: exact 3D joint (T, U, V) corner limit.
      if (length(vals) == 3L && !is.null(at) && length(at) > 0L) {
        corners3 <- .ordered_3val_endpoint_corners(vals, alpha, c_vec, law_T)
        if (length(corners3)) {
          single_at <- length(at) == 1L
          hit_c3 <- Filter(function(cs) {
            all(vapply(at, function(tv) .exact_endpoint_residual(sc_w, sc_x, cs$s_end, cs$t_end, tv) == 0, logical(1)))
          }, corners3)
          if (length(hit_c3)) {
            if (any(vapply(hit_c3, function(cs) isTRUE(cs$inf), logical(1)))) {
              .density_stop("The ordered product endpoint ordinate is infinite.", kind = "method")
            }
            return(.ordered_joint_uv_zero_plan(a, unit, c_vec, alpha, offset_vec, rows, method,
                                               mode = "endpoint", end_corners = hit_c3, law_T = law_T))
          }
        }
      }

      # Near-zero or near-boundary strictly interior single-point target on a 2-value unit:
      # integrate (T, U) jointly so narrow share regions (e.g. y = 1e-17 from decimal rescaling)
      # are resolved without relying on MCMC draws of U landing in [y, 100*y].
      if (length(vals) == 2L && length(res_at) == 1L && is.finite(res_at[1L]) && res_at[1L] != 0) {
        y_t1 <- res_at[1L]
        t_sc <- max(1, abs(vals[1L]), abs(vals[2L])) *
          max(1, abs(stats::median(a$draws[rows, unit$total], na.rm = TRUE)),
              if (is.finite(law_T$upper)) abs(law_T$upper) else 0,
              if (is.finite(law_T$lower)) abs(law_T$lower) else 0)
        near_zero_2 <- (onesign_zero || mixed_beta) && abs(y_t1) <= 1e-2 * t_sc
        near_end_2 <- FALSE
        if (is.finite(law_T$upper) && law_T$upper != 0) {
          near_end_2 <- near_end_2 || any(abs(y_t1 - law_T$upper * vals[vals != 0]) <= 1e-2 * t_sc)
        }
        if (is.finite(law_T$lower) && law_T$lower != 0) {
          near_end_2 <- near_end_2 || any(abs(y_t1 - law_T$lower * vals[vals != 0]) <= 1e-2 * t_sc)
        }
        if (near_zero_2 || near_end_2) {
          return(.ordered_joint_tu_plan(a, unit, c_vec, alpha, offset_vec, rows, method,
                                        mode = "target", y_target = y_t1, law_T = law_T))
        }
      }

      # Strictly interior single-point target on a mixed-sign 3+-value unit with total
      # bounded away from 0: compare posterior support hits between direct share
      # integration (V / (U, V) given T) and sampled-share inversion (T = y / S),
      # avoiding arbitrary cutoffs and sampled-share misses on concentrated totals.
      if (mixed_multi && length(res_at) == 1L && is.finite(res_at[1L]) && res_at[1L] != 0 &&
          (law_T$lower > 0 || law_T$upper < 0)) {
        split_units_m <- Filter(function(u) u$law$distribution == "ordered" && identical(u$split, unit$split),
                                a$fit$model$structured$units)
        if (!any(vapply(split_units_m, function(u) length(u$component) > 0L, logical(1)))) {
          T_dr <- a$draws[rows, unit$total]
          w_dr <- .ordered_unit_shares(a$draws[rows, , drop = FALSE], unit)
          I_p <- which(c_vec > 0); I_n <- which(c_vec < 0)
          sp_sum <- rowSums(w_dr[, I_p, drop = FALSE])
          sn_sum <- rowSums(w_dr[, I_n, drop = FALSE])
          sp_dr <- ifelse(sp_sum > 0, as.numeric(w_dr[, I_p, drop = FALSE] %*% c_vec[I_p]) / sp_sum, min(c_vec[I_p]))
          sn_dr <- ifelse(sn_sum > 0, as.numeric(w_dr[, I_n, drop = FALSE] %*% (-c_vec[I_n])) / sn_sum, min(-c_vec[I_n]))
          s_tar_dr <- res_at[1L] / T_dr
          n_uv <- sum(is.finite(s_tar_dr) & s_tar_dr > -sn_dr & s_tar_dr < sp_dr)
          s_cur_dr <- as.numeric(w_dr %*% c_vec)
          t_inv_dr <- ifelse(s_cur_dr != 0, res_at[1L] / s_cur_dr, NA_real_)
          t_fin <- T_dr[is.finite(T_dr)]
          n_t_bulk <- if (length(t_fin)) {
            t_rng <- range(t_fin)
            sum(is.finite(t_inv_dr) & t_inv_dr >= t_rng[1L] & t_inv_dr <= t_rng[2L])
          } else 0L
          if (n_uv > 0L && n_uv >= n_t_bulk) {
            return(.ordered_joint_uv_zero_plan(a, unit, c_vec, alpha, offset_vec, rows, method,
                                               mode = "target", y_target = res_at[1L], law_T = law_T))
          }
        }
      }

      if (at_d && (onesign_zero || mixed_beta || mixed_multi)) {
        if (onesign_zero && A > 1 + 1e-12) {
          draws_sub <- a$draws[rows, , drop = FALSE]
          disp_v <- offset_vec + draws_sub[, unit$total] * .ordered_unit_proj(draws_sub, unit, c_vec)$s
          x_direct <- disp_v
          attr(x_direct, "bt_direct_only") <- TRUE
          inverse_wu <- function(i, t_vec) {
            m <- length(i)
            res <- .ordered_joint_wu_zero_eval(a, rows[i], list(entry), alpha, I1, I0, A, B)
            list(value = numeric(m), log_jacobian = numeric(m),
                 log_density = res$log_density, quadrature_error = res$quadrature_error)
          }
          return(list(x = x_direct, log_kernel = NULL, gaussian = cbind(rep(0, n), rep(1, n)),
                      lower = rep(-Inf, n), upper = rep(Inf, n), nuisance = NULL,
                      inverse = inverse_wu, display = disp_v,
                      log_link = FALSE, two_sided_zero = FALSE))
        }
        r_ord <- .ordered_law_zero_order(law_T)
        if (onesign_zero && abs(A - 1) <= 1e-12 && r_ord > 1 + 1e-12) {
          if (is.finite(r_ord) && r_ord <= 2.5) {
            return(.ordered_joint_tu_plan(a, unit, c_vec, alpha, offset_vec, rows, method,
                                          mode = "zero", u_eval = 0, signed_direction = TRUE, law_T = law_T))
          }
          return(.ordered_share_chart_plan(a, unit, c_vec, alpha, offset_vec, rows, method, mode = "zero"))
        }
        if (mixed_beta && r_ord > 1 + 1e-12) {
          u_zero <- -vals[1L] / (vals[2L] - vals[1L])
          if (is.finite(r_ord) && r_ord <= 2.5) {
            return(.ordered_joint_tu_plan(a, unit, c_vec, alpha, offset_vec, rows, method,
                                          mode = "zero", u_eval = u_zero, signed_direction = FALSE, law_T = law_T))
          }
          return(.ordered_share_chart_plan(a, unit, c_vec, alpha, offset_vec, rows, method, mode = "fixed_total"))
        }
        if (mixed_multi && r_ord > 1 + 1e-12) {
          return(.ordered_joint_uv_zero_plan(a, unit, c_vec, alpha, offset_vec, rows, method, law_T = law_T))
        }
      }

      weights_T <- setNames(rep(1, length(unit$ids)), unit$ids)
      base_plan <- .ordinate_plan(a, weights_T, rows, method)
      if (method == "IWMDE") {
        sh_ids <- if (!is.null(unit$logits) && all(unit$logits %in% colnames(a$draws))) {
          unit$logits
        } else unit$shares[-length(unit$shares)]
        sh_ids <- setdiff(intersect(sh_ids, colnames(a$draws)), colnames(base_plan$nuisance))
        if (length(sh_ids)) base_plan$nuisance <- cbind(base_plan$nuisance, a$draws[rows, sh_ids, drop = FALSE])
      }
      proj <- .ordered_unit_proj(a$draws[rows, , drop = FALSE], unit, c_vec)
      base_plan$display <- offset_vec + a$draws[rows, unit$total] * proj$s
      base_plan$inverse <- function(i, t_vec) {
        m <- length(i)
        val <- numeric(m); lj <- rep(-Inf, m); ld <- rep(NA_real_, m); qerr <- 0
        diff_i <- vapply(t_vec, function(tv) .exact_offset_residual(sc_w, sc_x, tv), numeric(1))
        is_zero <- diff_i == 0
        if (any(is_zero)) {
          if (onesign_zero && A > 1) {
            idx_z <- which(is_zero)
            res_z <- .ordered_joint_wu_zero_eval(a, rows[i[idx_z]], list(entry), alpha, I1, I0, A, B)
            lj[idx_z] <- 0
            ld[idx_z] <- res_z$log_density
            qerr <- max(qerr, res_z$quadrature_error, na.rm = TRUE)
          } else if (min(vals) > 0 || max(vals) < 0) {
            s_z <- proj$s[i[is_zero]]
            ls_z <- proj$log_abs_s[i[is_zero]]
            ok_z <- is.finite(ls_z) & s_z != 0
            if (any(ok_z)) {
              idx_z <- which(is_zero)[ok_z]
              val[idx_z] <- 0
              lj[idx_z] <- -ls_z[ok_z]
            }
          } else {
            .density_stop("The ordered contrast zero ordinate requires a bounded or regular share regime.", kind = "method")
          }
        }
        nz <- !is_zero
        if (any(nz)) {
          s_nz <- proj$s[i[nz]]
          ls_nz <- proj$log_abs_s[i[nz]]
          ok_nz <- is.finite(ls_nz) & s_nz != 0
          if (any(ok_nz)) {
            idx_nz <- which(nz)[ok_nz]
            val[idx_nz] <- diff_i[idx_nz] / s_nz[ok_nz]
            lj[idx_nz] <- -ls_nz[ok_nz]
          }
        }
        list(value = val, log_jacobian = lj,
             log_density = if (any(!is.na(ld))) ld else NULL,
             quadrature_error = qerr)
      }
      return(base_plan)
    }

    # General contrast with scalar + random-share ordered units (e.g. marginal_means):
    # build per-row weight matrix W_row over (scalar_ids, ordered_total_ids).
    ord_ids <- vapply(ord_info$rand_units, function(e) e$unit$total, "")
    ord_groups <- setNames(vapply(ord_info$rand_units, function(e) e$unit$term, ""), ord_ids)
    ord_priors <- setNames(lapply(ord_info$rand_units, function(e) e$unit$law$total), ord_ids)
    ord_nulls <- list()
    ord_map <- setNames(lapply(ord_info$rand_units, `[[`, "unit"), ord_ids)
    for (e in ord_info$rand_units) {
      first_id <- e$unit$ids[1L]
      if (first_id %in% names(model$nulls)) ord_nulls[[e$unit$total]] <- model$nulls[[first_id]]
      sh_ids <- if (!is.null(e$unit$logits) && all(e$unit$logits %in% colnames(a$draws))) {
        e$unit$logits
      } else e$unit$shares[-length(e$unit$shares)]
      extra_nuisance_ids <- unique(c(extra_nuisance_ids, sh_ids))
    }
    ids <- c(names(sc_chart$weights), ord_ids)
    chart <- list(
      weights = setNames(rep(1, length(ids)), ids),
      groups = c(sc_chart$groups, ord_groups),
      priors = c(sc_chart$priors, ord_priors),
      nulls = c(sc_chart$nulls, ord_nulls),
      ordered = c(sc_chart$ordered, ord_map),
      scale_ids = sc_chart$scale_ids,
      multipliers = sc_chart$multipliers,
      null_scale_ids = sc_chart$null_scale_ids,
      null_multipliers = sc_chart$null_multipliers
    )
    W_row <- matrix(0, n, length(ids), dimnames = list(NULL, ids))
    if (length(sc_chart$weights)) {
      W_row[, names(sc_chart$weights)] <- matrix(sc_chart$weights, n, length(sc_chart$weights), byrow = TRUE)
    }
    draws_sub <- a$draws[rows, , drop = FALSE]
    for (e in ord_info$rand_units) {
      W_row[, e$unit$total] <- .ordered_unit_proj(draws_sub, e$unit, e$c_vec)$s
    }
    weights <- chart$weights
  } else {
    chart <- BayesTools::bt_linear_coordinates(model, weights)
    weights <- chart$weights
    ids <- names(weights)
  }
  shared <- .shared_sd_axes(a, ids)
  z <- a$draws[rows, ids, drop = FALSE]
  x <- if (is.null(W_row)) drop(z %*% weights) else rowSums(z * W_row)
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
  coefficients <- if (is.null(W_row)) sweep(moving, 2L, weights, "*") else moving * W_row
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
    nz_v <- v != 0
    if (any(nz_v)) {
      u_nz <- which(use)[nz_v]
      v_nz <- v[nz_v]
      f_nz <- from[nz_v]
      low <- x[u_nz] + (law$lower - f_nz) / v_nz
      high <- x[u_nz] + (law$upper - f_nz) / v_nz
      left[u_nz] <- pmax(left[u_nz], pmin(low, high))
      right[u_nz] <- pmin(right[u_nz], pmax(low, high))
    }
    if (!is.null(component$sd)) {
      var <- component$sd[use]^2
      gradient[use] <- gradient[use] - from * v / var
      precision[use] <- precision[use] + v^2 / var
    } else if (law$distribution == "normal") {
      p <- law$parameters
      gradient[use] <- gradient[use] + (p$mean - from) * v / p$sd^2
      precision[use] <- precision[use] + (v / p$sd)^2
    } else normal[use & (direction[, j] != 0)] <- FALSE
  }
  # For one moving coordinate with constant weight the endpoints are fixed exactly,
  # avoiding a tiny numerical displacement of a tested boundary such as tau = 0.
  if (length(ids) == 1L && is.null(W_row)) {
    for (component in laws) {
      bounds <- sort(c(component$law$lower, component$law$upper) * weights[1L])
      left[component$use] <- bounds[1L]
      right[component$use] <- bounds[2L]
    }
  }
  theta <- time <- NULL
  change_tau <- identical(ids, "tau") && is.null(W_row)
  component_slope <- all(ids %in% unlist(lapply(a$component_scale$roots, "[[", "ids"), use.names = FALSE))
  random <- length(ids) == 1L && is.null(W_row) && ids %in% c("rho", a$mv$structure$cor_id)
  ordinary <- setdiff(ids, names(chart$ordered))
  ord_loc <- all(!vapply(chart$ordered, function(u) isTRUE(u$scale_component), logical(1)))
  ord_sc <- length(chart$ordered) > 0L && all(vapply(chart$ordered, function(u) {
    isTRUE(u$scale_component) && !length(u$component)
  }, logical(1)))
  if (!is.null(shared)) {
    # The covariance varies along this chart. The fixed-variance Gaussian
    # shortcut does not apply, even if every moving prior is Normal.
    normal[] <- FALSE
  } else if (ord_loc && all(ordinary %in% a$design$ids)) {
    X <- a$design$matrix
    rate <- direction[, match(ordinary, ids), drop = FALSE]
    for (id in intersect(ordinary, names(model$modifiers))) {
      multiplier <- model$modifiers[[id]]
      if (is.character(multiplier)) multiplier <- a$draws[rows, multiplier]
      k <- match(id, ordinary)
      rate[, k] <- rate[, k] * multiplier
    }
    theta <- if (length(ordinary)) rate %*% t(X[, ordinary, drop = FALSE]) else matrix(0, n, nrow(X))
    # A total changes every increment in its slice in the retained share
    # proportions. Shared allocation coordinates are never re-sampled.
    for (unit in chart$ordered) {
      shares <- .ordered_unit_shares(a$draws[rows, , drop = FALSE], unit)
      effect <- shares %*% t(X[, unit$ids, drop = FALSE])
      theta <- theta + direction[, match(unit$total, ids)] * effect
    }
  } else if (!change_tau && !is.null(a$scale) && all(ordinary %in% a$scale$ids) &&
             (!length(chart$ordered) || ord_sc)) {
    X_s <- a$scale$matrix
    time <- if (length(ordinary)) {
      direction[, match(ordinary, ids), drop = FALSE] %*% t(X_s[, ordinary, drop = FALSE])
    } else matrix(0, n, nrow(X_s))
    for (unit in chart$ordered) {
      shares <- .ordered_unit_shares(a$draws[rows, , drop = FALSE], unit)
      effect <- shares %*% t(X_s[, unit$ids, drop = FALSE])
      time <- time + direction[, match(unit$total, ids)] * effect
    }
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
      proposed[, ids] <- if (length(ids) == 1L && is.null(W_row)) candidate / weights[1L] else {
        z[i, , drop = FALSE] + delta * direction[i, , drop = FALSE]
      }
      .shared_sd_likelihood(a, proposed, shared, chart$ordered)
    }
    for (component in laws) {
      use <- component$use[i]
      if (!any(use)) next
      j <- component$column
      changed <- if (length(ids) == 1L && is.null(W_row)) candidate[use] / weights[1L] else {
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
    stable <- setdiff(c(names(model$priors), unique(unname(c(chart$scale_ids, chart$null_scale_ids))),
                        extra_nuisance_ids), c(ids, moving_ids, shared))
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

  eval_plan <- function(plan_use, at_use, rows_use = rows, active_use = active) {
    if (isTRUE(plan_use$two_sided_zero)) {
      # Evaluate right-hand (0+), left-hand (0-), and paired pooled 0.5*(D+ + D-)
      # on one normalized chart and apply the parallelogram identity separately
      # to the batch and between-chain variance quadratic forms before taking max.
      raw <- BayesTools::bt_ordinate(
        x = plan_use$x, at = c(1, -1, 0), log_kernel = plan_use$log_kernel,
        lower = plan_use$lower, upper = plan_use$upper, gaussian = plan_use$gaussian,
        nuisance = plan_use$nuisance, ids = rows_use, chain = a$chain[rows_use], method = method,
        control = bt_control, population = list(chain = a$chain[keep], active = active_use),
        inverse = plan_use$inverse,
        normalization_chart = if (isTRUE(plan_use$log_link)) "logistic" else "tangent"
      )
      d_pos <- raw$values[1L]; d_neg <- raw$values[2L]; d_pool <- raw$values[3L]
      f_pos <- raw$finite_terms[1L]; f_neg <- raw$finite_terms[2L]
      vb <- ifelse(is.finite(raw$batch_variance), raw$batch_variance, 0)
      vc <- ifelse(is.finite(raw$between_variance), raw$between_variance, 0)
      v_b_diff <- max(0, 2 * vb[1L] + 2 * vb[2L] - 4 * vb[3L])
      v_c_diff <- max(0, 2 * vc[1L] + 2 * vc[2L] - 4 * vc[3L])
      se_diff <- sqrt(max(v_b_diff, v_c_diff))
      if ((f_pos == 0 && d_neg > 0) || (f_neg == 0 && d_pos > 0) ||
          (max(d_pos, d_neg) > 0 && abs(d_pos - d_neg) > max(3.5 * se_diff, 0.02 * max(d_pos, d_neg)))) {
        .density_stop(
          "The posterior density has unequal left and right limits at zero for this two-sided ordered total.",
          kind = "method"
        )
      }
      k_at <- length(at_use)
      raw$values <- rep(d_pool, k_at)
      raw$log_values <- rep(raw$log_values[3L], k_at)
      raw$relative_mcse <- rep(raw$relative_mcse[3L], k_at)
      raw$active_branch_relative_mcse <- rep(raw$active_branch_relative_mcse[3L], k_at)
      raw$sampling_relative_mcse <- rep(raw$sampling_relative_mcse[3L], k_at)
      raw$ess <- rep(raw$ess[3L], k_at)
      raw$max_weight_share <- rep(raw$max_weight_share[3L], k_at)
      raw$finite_terms <- rep(raw$finite_terms[3L], k_at)
      return(raw)
    }
    BayesTools::bt_ordinate(
      x = plan_use$x, at = at_use, log_kernel = plan_use$log_kernel,
      lower = plan_use$lower, upper = plan_use$upper, gaussian = plan_use$gaussian,
      nuisance = plan_use$nuisance, ids = rows_use, chain = a$chain[rows_use], method = method,
      control = bt_control, population = list(chain = a$chain[keep], active = active_use),
      inverse = plan_use$inverse,
      normalization_chart = if (isTRUE(plan_use$log_link)) "logistic" else "tangent"
    )
  }

  # When evaluating a grid that includes distinct special points (zero boundary,
  # lower/upper endpoints, or varying scalar split at zero), evaluate each chart group
  # separately and merge densities and diagnostics in the original grid order.
  ord_groups <- if (is.null(target$cases)) .ordered_special_point_groups(a, target$weights, rows, at) else NULL
  scalar_split <- is.null(ord_groups) && length(at) > 1L && any(at == 0) && !is.null(target$cases) && any(vapply(
    projected$branches[unique(projected$index[rows])],
    function(s) .select_varying_split(s, 0, variance_scale) != .select_varying_split(s, 1, variance_scale),
    logical(1)
  ))
  if (!is.null(ord_groups) || scalar_split) {
    if (!is.null(ord_groups)) {
      groups <- ord_groups$groups
      bulk_grp <- ord_groups$bulk_group
    } else {
      z_ix <- which(at == 0)
      p_ix <- setdiff(seq_along(at), z_ix)
      groups <- list(z_ix, p_ix)
      bulk_grp <- 2L
    }
    run_part <- function(at_sub) {
      plan_sub <- if (!is.null(target$cases)) {
        .scalar_plan(a, projected, rows, method, variance_scale = variance_scale, at = at_sub)
      } else {
        .ordinate_plan(a, target$weights, rows, method, at = at_sub)
      }
      out_sub <- eval_plan(plan_sub, at_sub)
      list(plan = plan_sub, result = out_sub,
           diagnostic = .density_diagnostics_row(a, method, label, at_sub, bt_control, length(rows), out_sub))
    }
    parts <- tryCatch(lapply(groups, function(g_idx) run_part(at[g_idx])), error = function(e) {
      reason <- conditionMessage(e)
      failure <- .density_diagnostics_row(a, method, label, at[1L], bt_control, length(rows), reason = reason)
      .density_stop(reason, failure, tag)
    })
    values <- numeric(length(at))
    for (gi in seq_along(groups)) values[groups[[gi]]] <- parts[[gi]]$result$values
    diagnostic <- do.call(rbind, lapply(parts, `[[`, "diagnostic"))
    ord <- order(unlist(groups, use.names = FALSE))
    diagnostic <- diagnostic[ord, , drop = FALSE]
    rownames(diagnostic) <- NULL
    if (plot) {
      bulk_plan <- parts[[bulk_grp]]$plan
      display <- if (is.null(bulk_plan$display)) bulk_plan$x else bulk_plan$display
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
      .ordinate_plan(a, target$weights, rows, method, at = at)
    }
    eval_plan(plan, at)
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
    if (is.null(scalar) && any(at == 0)) {
      p0 <- tryCatch(BayesTools::bt_linear_probability(a$fit$model, t$weights, 0,
                                                       conditional = conditional, event = t$gate),
                     error = function(e) NULL)
      if (!is.null(p0) && is.infinite(p0$density)) at <- at[at != 0]
    }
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
