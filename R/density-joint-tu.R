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
  can_dedup <- identical(a$family, "normal") && is.null(a$V) && is.null(a$bias) && is.null(a$mv) && is.null(a$selection) && is.null(a$cluster) && is.null(a$budget)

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
        .share_loglik(a, rep(r, m_p), eta_q, tau_q)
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
        nu <- BayesTools::bt_beta_quad_nodes(A, B, n_gl = n_gl_u, extra = extra_u)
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
  .robma_ordinate_plan(
    x = T_cur, direct = TRUE, inverse = inverse,
    display = offset_vec + T_cur * proj$s, two_sided_zero = two_sided_zero
  )
}

