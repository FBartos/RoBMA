# Exact 2D joint Rao-Blackwellized (W, U) zero evaluator for 1+ ordered units on
# one shared simplex with common zero-allocation coordinates I0 and A = sum(alpha[I1]) > 1.
# Integrates BOTH W = sum_k s_tilde_k T_k and U = sum_{I1} pi_j jointly given (D, rel_shares, eta)
# so neither 1/U nor 1/Z(U) is ever averaged over MCMC draws.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Zero density for ordered effects sharing an allocation
#'
#' `.ordinate_plan()` uses this integral when all contrasts vanish on a
#' common group of increments.
#'
#' @section Model and estimand of the shared zero density:
#' Given the gates and mixture choices, let moving totals \eqn{T_j} have
#' independent densities \eqn{f_j} and let \eqn{P\sim\mathrm{Dirichlet}(\alpha)}
#' be their common independent allocation. Other totals stay fixed.
#' The target at the offset is the continuous posterior density at zero of
#' \eqn{Y=\sum_j T_j c_j^\top P}. Condition on the remaining parameters,
#' relative shares and complementary total coordinates. The marginal density
#' averages these normalized conditionals over their posterior law.
#'
#' @section Derivation:
#' 1. Group the increments used by any contrast into `I1` and the others
#'    into `I0`. Dirichlet aggregation gives independent relative shares
#'    \eqn{w_1,w_0} (padded by zeros) and \eqn{U\sim\mathrm{Beta}(A,B)}.
#'    Then \eqn{P=w_0+U(w_1-w_0)} and `s_tilde` has entries
#'    \eqn{s_j=c_j^\top w_1}, so \eqn{Y=UW} with \eqn{W=s^\top T}.
#' 2. On the moving indices `mv_idx` set \eqn{d_j=s_j/\sum_{k\in M}s_k^2}
#'    and elsewhere set \eqn{d_j=0}. Thus \eqn{s^\top d=1}. Hold
#'    `T_zero` equal to \eqn{T-dW} fixed. The line \eqn{T(w)=T_0+dw}
#'    has constant volume factor which cancels in the conditional density.
#'    Intersect the prior intervals along this line to obtain `w_lo`, `w_hi`.
#'    `BayesTools::bt_log_density()` evaluates each active law at its new total.
#' 3. Write \eqn{F(w)=\prod_{j\in M} f_j(T_{0j}+d_j w)}. In the fitted data
#'    likelihood \eqn{L(w,u)}, replace all shared increments by
#'    \eqn{T_j(w)P(u)}. Expanding yields `eta_00` plus
#'    \eqn{u\eta_{01}+w(s_{w0}+u s_{w1})} and analogous shifts on log SD.
#'    With \eqn{b_{A,B}} the normalized beta density, the joint posterior is
#'    \deqn{p(w,u\mid\cdot)=F(w)b_{A,B}(u)L(w,u)/Z,\quad Z=\int_0^1 b_{A,B}(u)\int_{w_{\rm lo}}^{w_{\rm hi}} F(w)L(w,u)\,dw\,du.}
#' 4. Substitute \eqn{w=y/u}. At zero the Jacobian is \eqn{1/u}.
#'    Dividing the beta density by \eqn{u} lowers its first shape by one.
#'    The beta function ratio is `exp(log_inv_u_const)`, giving
#'    \deqn{p_Y(0\mid\cdot)=\frac{F(0)}{Z}\frac{A+B-1}{A-1}\int_0^1 b_{A-1,B}(u)L(0,u)\,du,\qquad A>1.}
#'    Replace this average by a single evaluation only when the location
#'    and log SD slopes in \eqn{u} both vanish at \eqn{w=0}.
#' 5. Component-specific scales on this allocation are unsupported. A shared
#'    log SD requires the full likelihood at the updated scale. The closed
#'    line integral requires no scale unit on this allocation, a row accepted by
#'    `.row_pure_gaussian_info()` and untruncated Normal priors on all
#'    moving totals. At fixed \eqn{u} write
#'    \eqn{r} for residuals at zero, \eqn{H} for their weighted precision and
#'    \eqn{x=s_{w0}+u s_{w1}}. Expanding the log kernel in \eqn{w} gives
#'    \deqn{a=\sum_{j\in M}d_j^2/\sigma_j^2+x^\top Hx,\quad b=\sum_{j\in M}d_j(\mu_j-T_{0j})/\sigma_j^2+x^\top Hr.}
#'    Completing the square gives `exp(log_Zw)` equal to
#'    \eqn{F(0)L(0,u)\sqrt{2\pi/a}\exp(b^2/(2a))}, with `prec` and `rhs` equal to \eqn{a,b}.
#' 6. Otherwise a single moving total uses `.ordered_prior_t_nodes()` and
#'    \eqn{dw=|s_j|\,dt} in absolute measure. Several use `BayesTools::bt_gl_rule()`
#'    on panels of width \eqn{\Delta} with weight multiplier \eqn{\Delta},
#'    and tails \eqn{w=c\pm h(1-x)/x} with multiplier \eqn{h/x^2}.
#'    `BayesTools::bt_beta_quad_nodes()` uses the two shape pairs above with
#'    extra share quantiles. Compare densities and integrated masses across
#'    quadrature orders. The reported maximum skips infinite row errors
#'    for both new and cached evaluations.
#'
#' @section What must not change:
#' Use one common share even for nonproportional contrasts. Fixed totals
#' contribute to `W_cur`. Only the numerator uses the shifted beta law.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/ordered-density.wl`, `maths/checks/ordered-density-branches.wl`,
#' `tests/testthat/test-maths-m6.R` and `tests/testthat/test-maths-m6-branches.R`.
#'
#' @param a Prepared analysis.
#' @param row_ids Posterior rows.
#' @param entries Ordered units and their contrast weights.
#' @param alpha Allocation concentrations.
#' @param I1,I0 Used and unused increment indices.
#' @param A,B Sums of concentrations in these two groups.
#' @return Row log densities and a quadrature error diagnostic.
#' @noRd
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

  n_num_c <- BayesTools::bt_beta_quad_nodes(A - 1, B, n_gl = 16L, extra = extra_u)
  n_num_f <- BayesTools::bt_beta_quad_nodes(A - 1, B, n_gl = 32L, extra = extra_u)
  n_den_c <- BayesTools::bt_beta_quad_nodes(A, B, n_gl = 16L, extra = extra_u)
  n_den_f <- BayesTools::bt_beta_quad_nodes(A, B, n_gl = 32L, extra = extra_u)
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
          rule_w <- BayesTools::bt_gl_rule(n_gl_w)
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
      n_num_f2 <- BayesTools::bt_beta_quad_nodes(A - 1, B, n_gl = 48L, extra = extra_u)
      n_den_f2 <- BayesTools::bt_beta_quad_nodes(A, B, n_gl = 48L, extra = extra_u)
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

