# Merge two disjoint branch plans into one single-call bt_ordinate plan,
# preserving exact chain order, combined population mass, ESS, and sampling budget.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' One posterior population across disjoint density plans
#'
#' `.ordinate_plan()` and `.merge_plan_list()` combine branches before the
#' single call to `BayesTools::bt_ordinate()` in `.ordinate_result()`.
#'
#' @section Model and estimand of a mixture ordinate:
#' Under the fitted posterior conditional on the requested event, let
#' \eqn{J} partition continuous rows into branches and \eqn{C} denote their
#' union. The continuous density, with atoms kept separately, is
#' \deqn{f(y)=\sum_j \Pr(C,J=j)\,\mathrm{E}[f_j(y\mid H)\mid C,J=j],}
#' where \eqn{H} denotes the nuisance coordinates within a branch.
#' Branch supports may overlap even though the row sets are disjoint.
#'
#' @section Derivation:
#' 1. With all rows used, each branch mean is multiplied by its row count
#'    divided by the full event count. Scatter `x`, bounds, exact Gaussian
#'    parameters, direct masks and display values into `idx_a` and `idx_b`.
#'    Offset the second stratum labels and use separate nuisance columns.
#' 2. `map_a` and `map_b` send each request back to its local row. Scatter
#'    kernels, inverse values, log Jacobians and direct densities back in
#'    request order. Keep the maximum quadrature diagnostic. For directional
#'    limits, ordinary rows need the same physical point `at_zero` on both
#'    sides and in the mean. For repeated targets `.ordinate_plan()` leaves
#'    it unset, so ordinary rows receive the direction codes instead.
#' 3. `.merge_plan_list()` repeats the operation on sorted unions of indices.
#'    `.robma_ordinate_plan()` passes the combined rows for one budget and one
#'    chain-based error calculation. A logistic chart takes precedence.
#'
#' @section What must not change:
#' Keep posterior row multiplicities, chain order and the full population
#' denominator. Strata separate numerical work without reweighting branches.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-m6.R`, `tests/testthat/test-maths-m6-branches.R`
#' and `tests/testthat/test-ordered-levels.R`.
#'
#' @param plan_a,plan_b Conditional plans for disjoint branches.
#' @param idx_a,idx_b Their positions in the combined population of active rows.
#' @param n Combined active row count.
#' @param at_zero Physical target for ordinary rows in a directional request.
#' @return One ordinate plan in the original active row order.
#' @noRd
.merge_ordinate_plans <- function(plan_a, idx_a, plan_b, idx_b, n, at_zero = NULL) {
  x <- numeric(n)
  x[idx_a] <- as.numeric(plan_a$x)
  x[idx_b] <- as.numeric(plan_b$x)
  st_a <- if (is.null(plan_a$stratum)) rep(1L, length(idx_a)) else match(plan_a$stratum, unique(plan_a$stratum))
  st_b <- if (is.null(plan_b$stratum)) rep(1L, length(idx_b)) else match(plan_b$stratum, unique(plan_b$stratum))
  stratum <- integer(n)
  stratum[idx_a] <- st_a
  stratum[idx_b] <- st_b + max(st_a)
  dm_a <- if (is.null(plan_a$direct)) rep(FALSE, length(idx_a)) else rep_len(plan_a$direct, length(idx_a))
  dm_b <- if (is.null(plan_b$direct)) rep(FALSE, length(idx_b)) else rep_len(plan_b$direct, length(idx_b))
  direct <- logical(n)
  direct[idx_a] <- dm_a
  direct[idx_b] <- dm_b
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
  log_link <- identical(plan_a$normalization_chart, "logistic") ||
    identical(plan_b$normalization_chart, "logistic")
  .robma_ordinate_plan(
    x = x, log_kernel = log_kernel, gaussian = gaussian, lower = lower, upper = upper,
    nuisance = nuisance, inverse = inverse, direct = direct, stratum = stratum,
    log_link = log_link, display = disp, two_sided_zero = two_sided
  )
}

# See .merge_ordinate_plans() for the model and derivation.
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

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Ordered density conditional on the totals
#'
#' `.ordinate_plan()` varies one group mass for a fixed-total contrast or
#' a finite boundary supplied by the allocation.
#'
#' @section Model and estimand of the conditional share density:
#' Under the ordered prior, shares \eqn{P\sim\mathrm{Dirichlet}(\alpha)}
#' multiply signed totals to give increments. At fixed totals, relative
#' shares and other posterior nuisance coordinates the target is the density
#' of \eqn{Y=D+Tc^\top P}. For several totals on one allocation take
#' \eqn{c=\sum_j T_j c_j} (`c_eff_mat`) and \eqn{T=1}. Average conditionals
#' over the posterior distribution of the fixed quantities.
#'
#' @section Derivation:
#' 1. Group the weights above their minimum in `I1`, or all nonzero
#'    weights for a one-sign zero boundary. With `I0` its complement, the
#'    group mass \eqn{U} has beta prior with summed shapes `A`, `B`,
#'    independent of the within-group proportions `w1_mat`, `w0_mat`.
#'    Thus \eqn{P(u)=w_0+u(w_1-w_0)}. Write
#'    \eqn{d_0=c^\top w_0} and \eqn{a=c^\top(w_1-w_0)} (`d0_vec`, `a_vec`).
#' 2. Let \eqn{F,b} be the beta CDF and density. For \eqn{q=F(u)},
#'    \eqn{dq=b(u)du}. The kernel on the unit interval is therefore just
#'    \eqn{L(F^{-1}(q))}. `eval_at_u` updates each shared unit by
#'    \eqn{X_jT_j[P(u)-P_{\rm cur}]} in location or log SD before
#'    `.conditional_loglik()` evaluates the fitted data likelihood.
#'    A component-specific scale unit on this allocation is unsupported.
#' 3. Solve \eqn{u_*=((y-D)/T-d_0)/a}. On \eqn{0\le u_*\le1},
#'    \deqn{f(y\mid\cdot)=\frac{L(u_*)b(u_*)}{|Ta|\int_0^1 L(F^{-1}(q))\,dq}.}
#'    Outside the interval the contribution vanishes. `inverse` returns
#'    `q_val`, the log derivative and the kernel evaluated at the physical
#'    share. `q_cur` keeps the sampled CDF away from numerical endpoints.
#' 4. At a one-sign zero with \eqn{A=1}, use \eqn{u_*=0,b(0)=B}.
#'    Only the side with sign \eqn{\mathrm{sign}(Ta)} receives this row.
#'    For two-sided support the paired mean gives it half weight, subject
#'    to the compatibility check in `.ordinate_result()`.
#'
#' @section What must not change:
#' Use the same share in every consumer. IWMDE nuisance columns must stay
#' fixed when the share changes. Keep the beta density in the Jacobian once.
#' Equal weights within a group project to their common value, but rounding the relative
#' shares can put an exact endpoint outside the computed support.
#' With three or more distinct weights, conditioning on proportions above the minimum
#' can miss a positive marginal density at the opposite extreme.
#' A singleton IWMDE branch fails because the sample SD of `a_vec` is undefined.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/ordered-density-branches.wl`, `tests/testthat/test-maths-m6-branches.R`
#' and `tests/testthat/test-ordered-levels.R`.
#'
#' @param a Prepared analysis with posterior draws and fitted designs.
#' @param unit Ordered term with its total and allocation identifiers.
#' @param c_vec Contrast weights on increments.
#' @param alpha Dirichlet concentrations in increment order.
#' @param offset_vec Remaining contribution in each selected row.
#' @param rows Selected posterior row indices.
#' @param method Requested density method.
#' @param mode Which point to evaluate.
#' @param c_eff_mat Optional effective weights by row.
#' @return A unit-interval plan with physical display draws and inverse.
#' @noRd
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
    bias_cols <- .iwmde_bias_nuisance(a, rows, drop_ids)
    if (ncol(bias_cols)) nuisance <- cbind(nuisance, bias_cols)
    if (stats::sd(a_vec) > 0) {
      nuisance <- cbind(nuisance, ordered_rel_slope = a_vec)
    }
  }
  .robma_ordinate_plan(
    x = q_cur, log_kernel = log_kernel, gaussian = NULL,
    lower = rep(0, n), upper = rep(1, n), nuisance = nuisance,
    inverse = inverse, display = offset_vec + T_foc * (d0_vec + a_vec * u_cur),
    two_sided_zero = two_sided_zero
  )
}

# Partition evaluation coordinates `at` into disjoint chart groups so zero boundaries,
# lower endpoints, upper endpoints, and interior points are each evaluated on their
# exact chart without cross-contamination, using exact compensated binary64 residuals.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Support points requiring separate ordered density calculations
#'
#' `.ordinate_result()` partitions a grid before building the conditional plans.
#'
#' @section Model and estimand of ordered support points:
#' For an ordered posterior contrast \eqn{D+\sum_j T_j c_j^\top P_j}
#' with scalar part \eqn{D}, the continuous density at a support boundary
#' uses its limit from within the support. Identify grid positions at an
#' exact offset or a nonzero product extreme where a different conditional
#' integral can be required.
#'
#' @section Derivation:
#' 1. `.ordered_contrast_info()` separates the ordered terms.
#'    `BayesTools::bt_linear_coordinates()` maps the model and remaining
#'    weights to scalar coordinates. Keep rows without moving scalars and
#'    group by their deterministic values `sc_x`, giving \eqn{D=w^\top x}.
#' 2. For a one-sign contrast touching zero, include the offset if the
#'    nonzero group shape exceeds one or equals one with finite total
#'    inverse moment. For mixed signs check the total inverse moment.
#'    For shared totals also consider the union of used increments with
#'    shape above one and a nonempty unused group.
#' 3. For one random ordered unit with a moving total, add finite two- or
#'    three-weight corners.
#'    `BayesTools::bt_exact_sum_prods()` forms the negated residuals from
#'    paired weights and coordinates, appending \eqn{(s_e,t_e)} for a corner
#'    and \eqn{(-1,y)} for the grid value. The helpers reverse the sign.
#'    \deqn{r_0=y-D,\qquad r_e=y-D-s_et_e.}
#'    Assign each position to its first exact zero residual. The remainder
#'    shares a bulk plan. `.ordinate_result()` restores the original order.
#'
#' @section What must not change:
#' These groups partition evaluation positions, not posterior draws.
#' Retain duplicate positions and distinguish nearby interior points.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordered-levels.R`.
#'
#' @param a Prepared analysis.
#' @param weights Named linear contrast.
#' @param rows Active posterior indices.
#' @param at Requested grid.
#' @return Index groups and bulk group number, or NULL for one calculation.
#' @noRd
.ordered_special_point_groups <- function(a, weights, rows, at) {
  if (length(at) <= 1L || !length(rows)) return(NULL)
  model <- a$fit$model
  ord_info <- .ordered_contrast_info(model, weights)
  if (is.null(ord_info) || isTRUE(ord_info$crossed)) return(NULL)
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

