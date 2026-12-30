.ordered_unit_shares <- function(draws, unit) {
  # An increment of several ordered factors has the product of their shares.
  if (length(unit$factors) > 1L) {
    return(Reduce(`*`, lapply(unit$factors, function(own) {
      own$ids <- unique(own$at)
      .ordered_unit_shares(draws, own)[, own$at, drop = FALSE]
    })))
  }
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

.exact_offset_residual <- function(sc_w, sc_x, at_val) {
  if (!length(sc_w)) return(at_val)
  -BayesTools::bt_exact_sum_prods(c(unname(sc_w), -1), c(unname(sc_x), at_val))
}

.exact_endpoint_residual <- function(sc_w, sc_x, s_end, t_end, at_val) {
  -BayesTools::bt_exact_sum_prods(c(unname(sc_w), s_end, -1), c(unname(sc_x), t_end, at_val))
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
  as_lo <- if (is.finite(t_lo)) BayesTools::bt_law_end_asymp(law_T, "lower") else NULL
  as_hi <- if (is.finite(t_hi)) BayesTools::bt_law_end_asymp(law_T, "upper") else NULL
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
  as_lo <- if (is.finite(t_lo)) BayesTools::bt_law_end_asymp(law_T, "lower") else NULL
  as_hi <- if (is.finite(t_hi)) BayesTools::bt_law_end_asymp(law_T, "upper") else NULL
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
        nz <- BayesTools::bt_beta_quad_nodes(A2, cs$A_other, n_gl = 32L)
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
  rule <- BayesTools::bt_gl_rule(n_gl)
  as_lo <- if (is.finite(t_lo)) BayesTools::bt_law_end_asymp(law_T, "lower") else NULL
  as_hi <- if (is.finite(t_hi)) BayesTools::bt_law_end_asymp(law_T, "upper") else NULL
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
  splits <- lapply(ord_units, function(u) vapply(u$factors, `[[`, "", "split"))
  split_counts <- table(unlist(splits))
  crossed <- unlist(splits[lengths(splits) > 1L])
  rand_units <- list()
  rand_inc <- character()
  for (u in ord_units) {
    use <- intersect(u$ids, names(w))
    if (!length(use)) next
    reduced <- BayesTools::bt_ordered_contrast(u, w)
    if (!length(reduced$unit$factors)) next
    if (length(u$factors) > 1L || u$split %in% crossed) return(list(crossed = TRUE))
    rand_units[[length(rand_units) + 1L]] <- list(
      unit = u,
      c_vec = reduced$weights,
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

# Build power-warped quadrature nodes (t_val, log_w) for int_{sgn*t > 0} |t|^-1 f_T(t) g(t) dt
# when 1 < r_ord <= 2.5, warping BOTH lo = 0 and any singular finite upper endpoint (order < 1).
.ordered_inv_t_nodes <- function(law, sgn, r_ord, n_gl = 32L, extra = numeric(0)) {
  lo <- if (sgn > 0) max(0, law$lower) else max(0, -law$upper)
  hi <- if (sgn > 0) max(0, law$upper) else max(0, -law$lower)
  if (!(hi > lo)) return(list(t = numeric(0), log_w = numeric(0), inv_mass_error = 0))
  rule <- BayesTools::bt_gl_rule(n_gl)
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
  as_hi <- if (is.finite(hi)) BayesTools::bt_law_end_asymp(law, end_side_hi) else NULL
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
  rule <- BayesTools::bt_gl_rule(n_gl)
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

  as_lo <- if (is.finite(lo)) BayesTools::bt_law_end_asymp(law, "lower") else NULL
  as_hi <- if (is.finite(hi)) BayesTools::bt_law_end_asymp(law, "upper") else NULL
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
  n_num <- BayesTools::bt_beta_quad_nodes(A - 1, B, n_gl = 32L)
  n_den <- BayesTools::bt_beta_quad_nodes(A, B, n_gl = 32L)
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

