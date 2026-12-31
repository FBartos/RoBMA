# Exact 2D (U, V) or 3D (T, U, V) joint Rao-Blackwellized zero chart for mixed-sign 3+
# component contrasts Y = T * U * ((s_pos + s_neg) * V - s_neg) = 0 with A1 = A_pos + A_neg > 1
# and r_ord > 1 (integrating T jointly whenever 1 < r_ord <= 2.5 so 1/|T| is never averaged over draws).
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Ordered density with three groups of increments
#'
#' `.ordinate_plan()` integrates mixed-sign contrasts at zero or an interior
#' point and three-weight contrasts at a nonzero support extreme.
#'
#' @section Model and estimand of the nested share integral:
#' The signed total \eqn{T} and shares \eqn{P\sim\mathrm{Dirichlet}(\alpha)}
#' are independent under the active prior. The target is the continuous
#' posterior density of \eqn{D+T c^\top P} at \eqn{D+y}. Hold the offset
#' \eqn{D}, other parameters and within-group proportions fixed in a posterior
#' row. Use \eqn{dG(t)=f_T(t)dt} when integrating the total and unit mass
#' at the sampled total when conditioning on it. Average the resulting
#' conditional densities over the remaining posterior draws.
#'
#' @section Derivation:
#' 1. Sum the concentrations for positive, negative and zero weights to get
#'    \eqn{a,b,c_0} (`A_pos`, `A_neg`, `A0`). Independent Gamma group sums
#'    give the combined nonzero share \eqn{U\sim\mathrm{Beta}(a+b,c_0)}
#'    and the positive fraction within it \eqn{V\sim\mathrm{Beta}(a,b)},
#'    independently. If there are no zeros, set \eqn{U=1}. Using padded
#'    within-group proportions from `norm_sub_row` gives
#'    \deqn{P(u,v)=w_0+u(w_--w_0)+uv(w_+-w_-).}
#'    Set \eqn{p=c^\top w_+, n=-c^\top w_-, h=p+n} (`s_pos`, `s_neg`, `s_tot`).
#'    Then \eqn{Y=T c^\top P=TU(hV-n)}.
#' 2. Let \eqn{L(t,u,v)} be the data likelihood replacing the allocation
#'    in every shared unit. With normalized beta densities \eqn{b_U,b_V},
#'    the joint posterior measure is \eqn{L\,dG\,b_Udu\,b_Vdv/Z}, where
#'    \deqn{Z=\int\int_0^1\int_0^1 L(t,u,v)b_V(v)b_U(u)\,dv\,du\,dG(t).}
#'    Substitute \eqn{v_y=(n+y/(tu))/h}. The density is \eqn{N(y)/Z} with
#'    \deqn{N(y)=\int\int_{0<v_y<1} L(t,u,v_y)b_V(v_y)b_U(u)\frac{du\,dG(t)}{|t|uh}.}
#'    Unit mass at one replaces \eqn{b_U(u)du} throughout when `has_zero` is false.
#' 3. At zero, `v0` is \eqn{n/h}. For random \eqn{U}, `log_inv_u` uses
#'    \deqn{b_U(u)/u=\frac{a+b+c_0-1}{a+b-1}b_{a+b-1,c_0}(u).}
#'    This requires \eqn{a+b>1}. The total needs finite inverse absolute
#'    moment. For zero order \eqn{1<r\le 2.5}, `.ordered_inv_t_nodes()`
#'    integrates both signs in the numerator and `.ordered_prior_t_nodes()`
#'    supplies the denominator. For higher orders divide by the sampled
#'    \eqn{|t|} inside the row density.
#' 4. For a nonzero target hold `tk` fixed and set \eqn{z=y/t}. With no
#'    zero weights use \eqn{u=1,v_y=(n+z)/h}. Outside \eqn{0<v_y<1} the
#'    contribution is zero. Inside, divide \eqn{b_V(v_y)L(t,1,v_y)/(|t|h)}
#'    by \eqn{\mathrm{E}_V[L(t,1,V)]}.
#' 5. For \eqn{c_0>0,z>0}, let \eqn{m=z/p} (`u_min`) and
#'    \eqn{u=m+(1-m)x}. The row contributes
#'    zero for \eqn{m\ge1}. Otherwise \eqn{uv_y=(nu+z)/h} and
#'    \eqn{u(1-v_y)=p(1-m)x/h}. Cancelling the powers of \eqn{u}
#'    gives the numerator measure `exp(lw_n)` before quadrature,
#'    \deqn{\frac{\mathrm{B}(b,c_0)(1-m)^{b+c_0-1}}{|t|h\,\mathrm{B}(a+b,c_0)\mathrm{B}(a,b)}\left(\frac{p}{h}\right)^{b-1}\left(\frac{nu+z}{h}\right)^{a-1} b_{b,c_0}(x)\,dx.}
#'    For negative \eqn{z} interchange \eqn{p,n} and \eqn{a,b} and use
#'    \eqn{-z} in this measure. Evaluate the original likelihood at `v_n`.
#' 6. For an endpoint regroup low, middle and high weights as zero, negative
#'    and positive groups respectively. Integrate the full prior for `log_Z`.
#'    For `log_N` sum each matching `.ordered_3val_endpoint_corners()` density
#'    times the likelihood at its total and \eqn{(u,v)=(0,0)} or \eqn{(1,1)}.
#' 7. Replacing the increments expands the predictor and log SD in
#'    \eqn{q=(u,uv,t,tu,tuv)^\top}, folding in `tk` when fixed.
#'    `BayesTools::bt_contributions()` can isolate unaffected location terms
#'    from the model and draws. With no scale unit on this allocation and a
#'    row accepted by `.row_pure_gaussian_info()`, the slope matrix `S_mat`,
#'    residual \eqn{r} and weighted precision \eqn{H} give
#'    \deqn{\log L=\ell_0+q^\top S^\top Hr-q^\top S^\top HSq/2.}
#'    `quad_in_t` collects the constant, linear and quadratic terms.
#'    Other rows use `.conditional_loglik()` at the updated location and
#'    common log SD. Component-specific scales on this allocation are unsupported.
#' 8. `BayesTools::bt_beta_quad_nodes()` takes the indicated shapes and
#'    extra knots from draws. Check the density and integrated masses
#'    across quadrature orders.
#'
#' @section What must not change:
#' Keep the full denominator even when the target restricts the numerator.
#' The endpoint groups are ordered by value irrespective of sign.
#' Build a plan per residual or matched endpoint. The inverse uses that
#' stored target and ignores `t_vec`.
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
#' @param end_corners Matching extreme points and their prior densities.
#' @param y_target Residual after removing the offset.
#' @param law_T Active law of the total.
#' @return A direct plan returning conditional log densities and a quadrature diagnostic.
#' @noRd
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
      nv_c <- BayesTools::bt_beta_quad_nodes(A_pos, A_neg, n_gl = 16L, extra = extra_v)
      nv_f <- BayesTools::bt_beta_quad_nodes(A_pos, A_neg, n_gl = 32L, extra = extra_v)
      if (has_zero) {
        if (mode == "zero") {
          nu_num_c <- BayesTools::bt_beta_quad_nodes(A1 - 1, A0, n_gl = 12L, extra = extra_u)
          nu_num_f <- BayesTools::bt_beta_quad_nodes(A1 - 1, A0, n_gl = 24L, extra = extra_u)
          log_inv_u <- log((A1 + A0 - 1) / (A1 - 1))
        }
        nu_den_c <- BayesTools::bt_beta_quad_nodes(A1, A0, n_gl = 8L, extra = extra_u)
        nu_den_f <- BayesTools::bt_beta_quad_nodes(A1, A0, n_gl = 16L, extra = extra_u)
        nv_den_c <- BayesTools::bt_beta_quad_nodes(A_pos, A_neg, n_gl = 8L, extra = extra_v)
        nv_den_f <- BayesTools::bt_beta_quad_nodes(A_pos, A_neg, n_gl = 16L, extra = extra_v)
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
            nz_t_c <- BayesTools::bt_beta_quad_nodes(p_lo_t, A0, n_gl = 12L, extra = z_ex)
            nz_t_f <- BayesTools::bt_beta_quad_nodes(p_lo_t, A0, n_gl = 24L, extra = z_ex)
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
          nu_d = BayesTools::bt_beta_quad_nodes(A1, A0, n_gl = n_gl_uv, extra = ex_u, probs = pr_uv, compact = use_compact),
          nv_d = BayesTools::bt_beta_quad_nodes(A_pos, A_neg, n_gl = n_gl_uv, extra = ex_v, probs = pr_uv, compact = use_compact)
        ))
      }
      np <- if (has_pos) .ordered_inv_t_nodes(law_T, 1, r_ord, n_gl = n_gl_t, extra = ex_t) else list(t = numeric(0), log_w = numeric(0), inv_mass_error = 0)
      nn <- if (has_neg) .ordered_inv_t_nodes(law_T, -1, r_ord, n_gl = n_gl_t, extra = ex_t) else list(t = numeric(0), log_w = numeric(0), inv_mass_error = 0)
      nt <- .ordered_prior_t_nodes(law_T, n_gl = n_gl_t, extra = ex_t)
      list(
        t_n = c(np$t, nn$t), lw_n = c(np$log_w, nn$log_w),
        t_z = nt$t, lw_z = nt$log_w,
        t_mass_err = max(abs(sum(exp(nt$log_w)) - 1), np$inv_mass_error, nn$inv_mass_error),
        nu_n = if (has_zero) BayesTools::bt_beta_quad_nodes(A1 - 1, A0, n_gl = n_gl_num_u, extra = extra_u) else NULL,
        nu_d = if (has_zero) BayesTools::bt_beta_quad_nodes(A1, A0, n_gl = n_gl_uv, extra = ex_u, probs = pr_uv, compact = use_compact) else NULL,
        nv_d = BayesTools::bt_beta_quad_nodes(A_pos, A_neg, n_gl = n_gl_uv, extra = ex_v, probs = pr_uv, compact = use_compact)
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
  inverse <- function(i, t_vec) {
    m <- length(i)
    res <- eval_uv_rows(i)
    list(value = numeric(m), log_jacobian = numeric(m),
         log_density = res$log_density, quadrature_error = res$quadrature_error)
  }
  .robma_ordinate_plan(
    x = T_foc, direct = TRUE, inverse = inverse,
    display = offset_vec + T_foc * proj$s
  )
}

