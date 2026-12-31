# Exact 2D joint Rao-Blackwellized (T, U) integrator for zero-boundary
# inverse-moment regimes (onesign A = 1 with 1 < r <= 2.5, or mixed-sign
# affine-Beta with 1 < r <= 2.5) and bounded product endpoints (B + q_end == 1).
# Integrates BOTH T and U jointly given (rel_shares, eta_i) so neither 1/T
# nor 1/Z(U) is ever averaged over MCMC draws.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Ordered density integrated over total and share
#'
#' `.ordinate_plan()` uses this conditional density at an offset, a nonzero
#' residual or a bounded endpoint of an ordered effect.
#'
#' @section Model and estimand of the total and share integral:
#' Given the active component, the signed total \eqn{T} has density \eqn{f_T}
#' and independent shares \eqn{P \sim \mathrm{Dirichlet}(\alpha)} give
#' increments \eqn{T P_j}. The target is the continuous posterior density of
#' \eqn{D+T c^\top P} at \eqn{D+y}. Fix the offset \eqn{D}, other parameters
#' and relative shares within two groups at a posterior draw. Let \eqn{L(t,u)}
#' be the fitted data likelihood with total \eqn{t} and group mass \eqn{u}.
#' Average the normalized conditional densities over these nuisance draws.
#'
#' @section Derivation:
#' 1. Sum the independent unit-rate Gamma variables underlying the Dirichlet
#'    within `I1` and `I0`. Their shapes are `A` and `B`. Dividing the first
#'    sum by the grand sum gives \eqn{U \sim \mathrm{Beta}(A,B)}, independent of
#'    both normalized groups. With padded proportions `w1_mat` and `w0_mat`,
#'    \deqn{P(u)=w_0+u(w_1-w_0), \qquad S(u)=c^\top P(u)=s_0+hu.}
#'    For a one-sign zero, group all nonzero weights together, giving
#'    \eqn{s_0=0,h=c^\top w_1} even for negative weights. Otherwise use
#'    the two sorted weights \eqn{c_0<c_1} and \eqn{s_0=c_0,h=c_1-c_0}.
#' 2. Write \eqn{b_{A,B}(u)=u^{A-1}(1-u)^{B-1}/\mathrm{B}(A,B)}.
#'    The joint posterior is \eqn{f_T(t)b_{A,B}(u)L(t,u)/Z}, where
#'    \deqn{Z=\int f_T(t)\int_0^1 b_{A,B}(u)L(t,u)\,du\,dt.}
#'    Replacing every shared allocation gives the predictor
#'    \eqn{\eta_{\rm base}+t s_{t0}+u s_{u0}+tu s_{tu}}. The analogous
#'    `sc_t0`, `sc_u0`, `sc_tu` shift the log SD. `BayesTools::bt_contributions()`
#'    supplies location terms from the model and draws when they can
#'    be removed before adding these slopes.
#' 3. Solve \eqn{y=tS(u)} for \eqn{u_y=(y/t-s_0)/h}.
#'    The density is \eqn{N(y)/Z}, with `.ordered_2val_target_t_nodes()` supplying
#'    the measure before multiplication by the likelihood for nonzero targets.
#'    \deqn{N(y)=\int_{0<u_y<1} f_T(t)b_{A,B}(u_y)L(t,u_y)\frac{dt}{|th|}.}
#' 4. At a mixed-sign zero use `u_eval` inside the interval. At a one-sign
#'    boundary \eqn{A=1}, so \eqn{b_{1,B}(0)=B}. Keep only totals whose
#'    \eqn{th} points to the requested side. With two sides, `.ordinate_result()`
#'    reports their mean only if the limits are compatible. `.ordered_inv_t_nodes()`
#'    integrates \eqn{f_T(t)/|t|} on each selected side. At a nonzero extreme
#'    sum \eqn{\exp(\mathrm{log\_f\_end})L(t_e,u_e)} over matching corners
#'    from `.ordered_2val_endpoint_corners()` to obtain the numerator.
#' 5. Component-specific scales on this allocation are unsupported. A shared
#'    log SD uses the full likelihood at the updated scale. Otherwise a row
#'    accepted by `.row_pure_gaussian_info()` with uniform \eqn{U} admits a
#'    closed inner integral. Subtract `d_eta0` from the base residuals to
#'    get \eqn{r} at \eqn{(t,0)}.
#'    With precision matrix \eqn{H} and slope `su_t` equal to \eqn{s}, set
#'    \eqn{a=s^\top Hs,b=r^\top Hs}. Completing the square gives
#'    \deqn{\int_0^1 L(t,u)\,du=L(t,0)e^{b^2/(2a)}\sqrt{2\pi/a}\Pr[0<N(b/a,1/a)<1].}
#'    `.log_norm_01_mass()` evaluates the probability. For negligible `a_u`
#'    use the constant limit. The general rule pairs `.ordered_prior_t_nodes()`
#'    with `BayesTools::bt_beta_quad_nodes()` for shapes `A`, `B`, using
#'    posterior quantiles as extra knots.
#' 6. Check the relative change in the density and the integrated masses
#'    as the quadrature orders increase.
#'
#' @section What must not change:
#' Use the same nuisance draw in both integrals. The inverse Jacobian occurs
#' once in the numerator. Each side uses the full normalizer.
#' Build a plan per residual or matched endpoint. The inverse reads
#' `t_vec` only to select a side or the paired mean at a two-sided zero.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/ordered-density.wl` and `tests/testthat/test-maths-m6.R`.
#'
#' @param a Prepared analysis with posterior draws and fitted designs.
#' @param unit Ordered term with its total and allocation identifiers.
#' @param c_vec Contrast weights on increments.
#' @param alpha Dirichlet concentrations in increment order.
#' @param offset_vec Remaining contribution in each selected row.
#' @param rows Selected posterior row indices.
#' @param method Requested density method. Both use the direct conditional density here.
#' @param mode Which point to evaluate.
#' @param u_eval Share at zero.
#' @param signed_direction Whether nonzero weights have one sign at zero.
#' @param end_corners Matching product extremes and their limiting densities.
#' @param y_target Requested residual after subtracting the offset.
#' @param law_T Active prior law for the total.
#' @return A direct plan whose inverse returns log densities and a quadrature diagnostic.
#' @noRd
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

