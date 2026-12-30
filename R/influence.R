vif <- function(object, ...) UseMethod("vif")

.vif_brma_x <- function(x, ...) vif.brma(x, ...)
.vif_brma_mod <- function(mod, ...) vif.brma(mod, ...)

vif.default <- function(object, ...) {
  if (inherits(object, "rma") && requireNamespace("metafor", quietly = TRUE)) {
    return(do.call(getExportedValue(asNamespace("metafor"), "vif"),
                   c(list(object), list(...)), envir = asNamespace("metafor")))
  }
  if (isNamespaceLoaded("car")) {
    return(do.call(getExportedValue(asNamespace("car"), "vif"),
                   c(list(object), list(...)), envir = asNamespace("car")))
  }
  .unsupported(paste0("vif() for objects of class '", paste(class(object), collapse = "', '"), "'"))
}

.check_depth <- function(a, unit, depth) {
  if (!identical(unit, "estimate")) .unsupported("Cluster-level residuals")
  if (!is.character(depth) || length(depth) != 1L || !depth %in% c("marginal", "cluster", "estimate")) {
    .invalid("Unknown conditioning depth.")
  }
  if (depth == "cluster" && (!a$multilevel || !is.null(a$mv))) {
    .unsupported("Cluster residuals without a specialized cluster effect")
  }
}

.require_gls <- function(a) {
  if (!.estimate_family(a) || .selected(a)) {
    .unsupported("Gaussian projection diagnostics for selection and count outcomes")
  }
}

# See `.gls_geometry()` and `.vif_draws()` for averages over the selected draws.
.diagnostic_rows <- function(a, max_samples, known_only = FALSE) {
  if (!is.numeric(max_samples) || length(max_samples) != 1L || is.na(max_samples) ||
      max_samples < 1 || max_samples != floor(max_samples)) {
    .invalid("Supply a positive integer or Inf for max_samples.")
  }
  n <- nrow(a$draws)
  if (max_samples >= n || (known_only && is.null(a$V))) return(seq_len(n))
  warning(warningCondition(paste("Using", max_samples, "evenly spaced draws for the diagnostic."),
                           class = "RoBMA_diagnostic_thinning", call = NULL))
  as.integer(round(seq(1, n, length.out = max_samples)))
}

# The marginal covariance of a draw is V plus the weighted kernels scaled by
# the heterogeneity SDs. Fitting powers divide the independent variances.
# See `.gls_geometry()` for the fitting covariance represented by these kernels.
.marginal_inputs <- function(a) {
  k <- length(a$se)
  power <- .case_power(a)
  owner <- NULL
  if (!is.null(a$V)) {
    if (any(power != 1)) .unsupported("Weighted known-covariance diagnostics")
    V <- a$V
    kernels <- a$mv$kernel
    weights <- .mv_weights(a, a$draws)
    partition <- a$mv$partition
    if (!is.null(a$component_scale)) owner <- as.integer(.block_owner(a))
  } else {
    V <- diag(a$se^2 / power, k)
    kernels <- list(diag(1 / power, k))
    weights <- matrix(1, nrow(a$draws), 1L)
    partition <- seq_len(k)
    if (!is.null(a$cluster)) {
      rho <- a$draws[, "rho"]
      kernels <- c(kernels, list(outer(a$cluster, a$cluster, "==") + 0))
      weights <- unname(cbind(1 - rho, rho))
      partition <- unname(split(partition, a$cluster))
    }
  }
  storage.mode(V) <- storage.mode(weights) <- "double"
  list(V = V, kernels = kernels, weights = weights, owner = owner, partition = lapply(partition, as.integer))
}

# Whiten the design before fitting. Q Q' is the hat matrix only in that
# whitened space. Return to outcome coordinates for leverage and residuals.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' GLS leverage and internally standardized residuals
#'
#' Used by `hatvalues.brma()` and `rstandard.brma()` on Gaussian fits.
#'
#' @section Model and estimand of posterior projection diagnostics:
#' For each draw, \eqn{Y\sim N(B\beta,M)} with design basis \eqn{B} of the
#' fitted moderators and applicable bias slopes. For known sampling
#' covariance \eqn{V}, \eqn{M=V+\sum_h a_h D_h K_h D_h} where `weights` \eqn{a_h}
#' combine kernels and `owner` selects diagonal scale multipliers \eqn{D_h}.
#' Otherwise write \eqn{C_{ij}=\rho\tau_i\tau_j 1[g_i=g_j]} and
#' \eqn{d_i=se_i^2+(1-\rho)\tau_i^2}, taking \eqn{\rho=0} without clusters.
#' Then \eqn{M=C+\mathrm{diag}(d)}. Fitting uses precision
#' \eqn{P=[C+\mathrm{diag}(d_i/w_i)]^{-1}} for powers \eqn{w_i}, or \eqn{M^{-1}} with known V.
#' Report posterior means of leverage and of the residual, its SD and
#' their ratio, each computed separately at the requested depth.
#'
#' @section Derivation:
#' 1. Minimize \eqn{(y-Bb)^\top P(y-Bb)}. For \eqn{R^\top R=P} take `Q`
#'    spanning \eqn{RB}. The projection onto fitted values is
#'    \deqn{H=B(B^\top PB)^{-1}B^\top P=R^{-1}QQ^\top R.}
#'    Thus `X` and `PX` can be \eqn{R^{-1}Q} and \eqn{R^\top Q}. Their row
#'    inner products give leverage. For `rank_one` use the precision
#'    in `.rank_one_terms()` and normalize \eqn{B,PB} by the same right
#'    inverse Cholesky factor of \eqn{B^\top PB}.
#' 2. Start with \eqn{A=I-H}. Subtracting the fitted cluster prediction
#'    \eqn{CPAy} replaces \eqn{A} by \eqn{(I-CP)A}. Removing all fitted random
#'    effects instead leaves \eqn{V_f P A}, where \eqn{V_f=V} for known sampling
#'    covariance and \eqn{\mathrm{diag}(se_i^2/w_i)} otherwise. For independent
#'    rows the multiplier reduces to \eqn{se_i^2/d_i}.
#' 3. For the chosen transform, `residual` is \eqn{Ay} and `v` is
#'    \eqn{\mathrm{diag}(AMA^\top)}. With \eqn{P=M^{-1}} the marginal covariance
#'    simplifies to \eqn{M-XX^\top} and at estimate depth to
#'    \eqn{VPV-(V\,PX)(V\,PX)^\top}. These identities also apply in the native route.
#' 4. Accumulate `totals` including each ratio \eqn{(Ay)_i/\sqrt{v_i}},
#'    undefined for exact zero variance. Divide by the selected draw count.
#'    If the columns of \eqn{V} lie in the fitted span, \eqn{B^\top P(I-H)=0}
#'    implies \eqn{VP(I-H)=0} at estimate depth. The rank-one path can
#'    miss this zero and return a finite ratio or reject the variance.
#'
#' @section What must not change:
#' Keep the observation covariance in the sandwich even with fitting powers.
#' Use the design of each draw. A whitened projection alone gives different coordinates.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-influence.R`
#' * `tests/testthat/test-phase-ab-regressions.R`
#'
#' @param a Prepared analysis.
#' @param rows Selected posterior indices.
#' @param depth Marginal, cluster or estimate conditioning.
#' @param residuals Whether to calculate residual diagnostics too.
#' @return Row means of the requested diagnostics across draws.
#' @noRd
.gls_geometry <- function(a, rows, depth = "marginal", residuals = FALSE) {
  .require_gls(a)
  tau <- .prediction_scales(a)
  k <- length(a$se)
  w <- .case_power(a)
  independent <- is.null(a$cluster) && is.null(a$V)
  identity <- diag(k)
  totals <- matrix(0, k, 4L, dimnames = list(.study_names(a), c("hat", "resid", "se", "z")))
  for (group in .design_classes(a, rows)) {
    design <- group$X
    base_qr <- qr(design)
    rank <- base_qr$rank
    basis <- design[, base_qr$pivot[seq_len(rank)], drop = FALSE]
    if (residuals) {
      rows_exact <- if (rank == k) rep(TRUE, k) else {
        diag_hat <- rowSums(qr.Q(qr(basis))^2)
        candidates <- which(abs(diag_hat - 1) < 1e-10)
        keep <- rep(FALSE, k)
        for (j in candidates) {
          keep[j] <- qr(basis[-j, , drop = FALSE], tol = 1e-12)$rank < rank
        }
        keep
      }
    }
    if (!independent && !is.null(a$V) && !is.null(a$mv$rank_one)) {
      if (any(w != 1)) .unsupported("Weighted known-covariance diagnostics")
      plan <- a$mv$rank_one
      l <- plan$loading
      d_v <- plan$diagonal
      kern <- plan$kernel
      r_idx <- rows[group$index]
      tau_g <- tau[r_idx, , drop = FALSE]
      n_g <- length(r_idx)
      d_mat <- sweep(sweep(tau_g^2, 2L, kern, "*"), 2L, d_v, "+")
      if (any(!is.finite(d_mat) | d_mat <= 0)) .precision_unavailable(r_idx[1L], 0)
      sum_l2 <- sum(l^2)
      row_bound <- apply(d_mat, 1L, max) + sum_l2
      bad_cond <- which(apply(d_mat, 1L, min) <= 2e-10 * row_bound)
      for (b_i in bad_cond) .precision(diag(d_mat[b_i, ], k) + tcrossprod(l), r_idx[b_i])
      is_est <- identical(depth, "estimate")
      if (residuals) exact_mask <- rows_exact & (rank == k | (l == 0) | sum(l != 0) <= 1L)
      if (rank == 1L) {
        b1 <- basis[, 1L]
        inv_d <- 1 / d_mat
        u_mat <- sweep(inv_d, 2L, l, "*")
        denom <- 1 + as.numeric(u_mat %*% l)
        b_inv <- sweep(inv_d, 2L, b1, "*")
        u_b <- as.numeric(u_mat %*% b1)
        g_mat <- b_inv - sweep(u_mat, 1L, u_b / denom, "*")
        s_vec <- as.numeric(g_mat %*% b1)
        if (any(!is.finite(s_vec) | s_vec <= 0)) .unsupported("An ill-conditioned GLS design")
        inv_sqrt_s <- 1 / sqrt(s_vec)
        px_mat <- sweep(g_mat, 1L, inv_sqrt_s, "*")
        x_mat <- outer(inv_sqrt_s, b1)
        totals[, "hat"] <- totals[, "hat"] + colSums(x_mat * px_mat)
        if (residuals) {
          px_y <- as.numeric(px_mat %*% a$y)
          res_mat <- sweep(-sweep(x_mat, 1L, px_y, "*"), 2L, a$y, "+")
          v_mat <- sweep(d_mat, 2L, l^2, "+") - x_mat^2
          if (is_est) {
            u_res <- rowSums(u_mat * res_mat)
            m_inv_res <- inv_d * res_mat - sweep(u_mat, 1L, u_res / denom, "*")
            l_minv_res <- as.numeric(m_inv_res %*% l)
            res_mat <- sweep(m_inv_res, 2L, d_v, "*") + outer(l_minv_res, l)
            diag_minv <- inv_d - sweep(u_mat^2, 1L, denom, "/")
            minv_l <- sweep(u_mat, 1L, denom, "/")
            l_minv_l <- (denom - 1) / denom
            diag_vmv <- sweep(diag_minv, 2L, d_v^2, "*") +
              sweep(minv_l, 2L, 2 * d_v * l, "*") + outer(l_minv_l, l^2)
            l_px <- as.numeric(px_mat %*% l)
            vpx <- sweep(px_mat, 2L, d_v, "*") + outer(l_px, l)
            v_mat <- diag_vmv - vpx^2
          }
          if (any(exact_mask)) {
            res_mat[, exact_mask] <- 0
            v_mat[, exact_mask] <- 0
          }
          if (any(!is.finite(v_mat)) || any(v_mat[, !exact_mask, drop = FALSE] <= 0)) {
            .unsupported("Unresolved GLS residual variance")
          }
          se_mat <- sqrt(v_mat)
          z_mat <- matrix(NA_real_, n_g, k)
          z_mat[, !exact_mask] <- res_mat[, !exact_mask, drop = FALSE] / se_mat[, !exact_mask, drop = FALSE]
          totals[, "resid"] <- totals[, "resid"] + colSums(res_mat)
          totals[, "se"] <- totals[, "se"] + colSums(se_mat)
          totals[, "z"] <- totals[, "z"] + colSums(z_mat)
        }
      } else {
        for (idx_row in seq_len(n_g)) {
          d_i <- d_mat[idx_row, ]
          inv_d <- 1 / d_i
          u <- l * inv_d
          denom <- 1 + sum(l * u)
          G <- inv_d * basis - outer(u, as.numeric(crossprod(u, basis)) / denom)
          S <- crossprod(basis, G)
          rc_s <- rcond(S)
          if (!is.finite(rc_s) || rc_s <= 1e-24) .unsupported("An ill-conditioned GLS design")
          R_s <- tryCatch(chol(S), error = function(e) .unsupported("An ill-conditioned GLS design"))
          X <- t(backsolve(R_s, t(basis), transpose = TRUE))
          PX <- t(backsolve(R_s, t(G), transpose = TRUE))
          totals[, "hat"] <- totals[, "hat"] + rowSums(X * PX)
          if (!residuals) next
          residual <- drop(a$y - X %*% crossprod(PX, a$y))
          v <- (d_i + l^2) - rowSums(X^2)
          if (is_est) {
            m_inv_res <- inv_d * residual - u * (sum(u * residual) / denom)
            residual <- d_v * m_inv_res + l * sum(l * m_inv_res)
            diag_minv <- inv_d - (u^2) / denom
            minv_l <- u / denom
            l_minv_l <- (denom - 1) / denom
            diag_vmv <- d_v^2 * diag_minv + 2 * d_v * l * minv_l + l^2 * l_minv_l
            VPX <- d_v * PX + outer(l, as.numeric(crossprod(l, PX)))
            v <- diag_vmv - rowSums(VPX^2)
          }
          residual[exact_mask] <- v[exact_mask] <- 0
          if (any(!is.finite(v)) || any(v[!exact_mask] <= 0)) .unsupported("Unresolved GLS residual variance")
          se <- sqrt(v)
          z <- rep(NA_real_, k)
          z[!exact_mask] <- residual[!exact_mask] / se[!exact_mask]
          totals[, 2:4] <- totals[, 2:4] + cbind(residual, se, z)
        }
      }
      next
    }
    # Residual variances of weighted fits and at the cluster depth stay below.
    if (!is.null(a$V) || (rank > 0L && (!residuals || (all(w == 1) && depth != "cluster")))) {
      input <- .marginal_inputs(a)
      # The projection does not depend on the units of the columns
      basis <- sweep(basis, 2L, apply(abs(basis), 2L, max), "/")
      res_cpp <- .Call(
        C_rm_mv_gls_geometry,
        as.double(a$y), input$V, input$kernels, input$weights, tau, input$owner, input$partition, basis,
        as.integer(rows[group$index]), isTRUE(residuals),
        identical(depth, "estimate"),
        if (residuals) as.logical(rows_exact) else NULL
      )
      if (is.list(res_cpp) && !is.null(res_cpp$error)) {
        if (identical(res_cpp$error, "precision")) .precision_unavailable(res_cpp$draw, res_cpp$value)
        if (identical(res_cpp$error, "ill_conditioned")) .unsupported("An ill-conditioned GLS design")
        .unsupported("Unresolved GLS residual variance")
      }
      totals <- totals + res_cpp
      next
    }
    for (i in rows[group$index]) {
      if (independent) {
        variance <- tau[i, ]^2 + a$se^2
        scale <- sqrt(w / variance)
        transformed <- scale * basis
      } else {
        cov <- .covariance_frame(a, i, tau)
        R <- cov$R
        transformed <- R %*% basis
      }
      factor <- qr(transformed, tol = 1e-12)
      if (factor$rank < rank) .unsupported("An ill-conditioned GLS design")
      Q <- qr.Q(factor)
      if (independent) {
        leverage <- rowSums(Q^2)
      } else {
        X <- backsolve(R, Q)
        PX <- crossprod(R, Q)
        leverage <- rowSums(X * PX)
      }
      totals[, "hat"] <- totals[, "hat"] + leverage
      if (!residuals) next
      if (independent) {
        residual <- qr.resid(factor, scale * a$y) / scale
        # Fitting powers w alter the projection but not Var(y).
        v <- rowSums(((identity - tcrossprod(Q)) / scale)^2 * rep(w, each = k))
        if (depth == "estimate") {
          multiplier <- a$se^2 / variance
          residual <- multiplier * residual
          v <- multiplier^2 * v
        }
        exact <- rows_exact
      } else {
        A <- identity - tcrossprod(X, PX)
        if (depth == "estimate") A <- cov$V %*% cov$P %*% A
        if (depth == "cluster") A <- (identity - cov$between %*% cov$P) %*% A
        residual <- drop(A %*% a$y)
        v <- rowSums((A %*% cov$M) * A)
        # The residual weights P (y - X beta) by a covariance, and P (y - X beta)
        # is zero in the exact rows.
        weight <- switch(depth, estimate = cov$V, cluster = diag(diag(cov$M - cov$between), k), cov$M)
        exact <- rowSums(weight[, !rows_exact, drop = FALSE] != 0) == 0
      }
      residual[exact] <- v[exact] <- 0
      if (any(!is.finite(v)) || any(v[!exact] <= 0)) .unsupported("Unresolved GLS residual variance")
      se <- sqrt(v)
      z <- rep(NA_real_, k)
      z[!exact] <- residual[!exact] / se[!exact]
      totals[, 2:4] <- totals[, 2:4] + cbind(residual, se, z)
    }
  }
  totals / length(rows)
}

# See `.gls_geometry()` for leverage.
hatvalues.brma <- function(model, max_samples = Inf, ...) {
  a <- .analysis(model)
  .no_dots(...)
  .gls_geometry(a, .diagnostic_rows(a, max_samples, TRUE))[, "hat"]
}

# See `.gls_geometry()` for internal standardization.
rstandard.brma <- function(model, unit = "estimate", conditioning_depth = "marginal",
                           max_samples = Inf, ...) {
  a <- .analysis(model)
  .no_dots(...)
  .check_depth(a, unit, conditioning_depth)
  result <- .gls_geometry(a, .diagnostic_rows(a, max_samples, TRUE), conditioning_depth, TRUE)
  as.data.frame(result[, c("resid", "se", "z"), drop = FALSE])
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Outcome and Pearson residuals
#'
#' Residual summaries for fitted rows. Other modes delegate to
#' `.gls_geometry()` and `.studentized()`.
#'
#' @section Model and estimand of residuals at a specified depth:
#' For observed effect \eqn{y_i} and posterior draw \eqn{s}, let \eqn{m_{si}} be
#' the conditional location from `.blup_draws()` including the requested
#' bias terms. Outcome residuals average \eqn{e_{si}=y_i-m_{si}}.
#' For Gaussian fits without selection, Pearson residuals average
#' \eqn{e_{si}/\sqrt{v_{si}}} under the original observation law.
#'
#' @section Derivation:
#' 1. Keep fixed terms at marginal depth, add fitted cluster effects at
#'    cluster depth, or retain all fitted effects at estimate depth.
#'    For ordinary Gaussian clusters with powers \eqn{w_i}, the shared
#'    effect update in `.blup_draws()` uses \eqn{se_i^2/w_i+u_i^2}
#'    although the powered likelihood gives \eqn{(se_i^2+u_i^2)/w_i},
#'    where \eqn{u_i^2=(1-\rho)\tau_i^2}.
#' 2. Start `variance` at \eqn{V_{ii}}. Independent sampling and fresh random
#'    deviations add variances. Add total row variance \eqn{\tau_{si}^2}
#'    (the diagonal random variance for known V), \eqn{(1-\rho_s)\tau_{si}^2}
#'    at cluster depth, or zero at estimate depth.
#' 3. Take column means of `error` or the draw-specific ratios.
#'
#' @section What must not change:
#' Likelihood powers do not divide the Pearson variance.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-influence.R`
#'
#' @param object A fitted analysis.
#' @param type Residual summary.
#' @param unit Estimate deletion unit.
#' @param conditioning_depth Effects retained.
#' @param bias_adjusted Whether to remove the bias shift.
#' @param max_samples Draw limit for eligible diagnostics.
#' @param ... Unused.
#' @return One residual per estimate.
#' @noRd
residuals.brma <- function(object, type = "outcome", unit = "estimate",
                           conditioning_depth = "marginal", bias_adjusted = FALSE, max_samples = Inf, ...) {
  a <- .analysis(object)
  .no_dots(...)
  .check_depth(a, unit, conditioning_depth)
  if (!is.character(type) || length(type) != 1L || is.na(type)) .invalid("Supply a residual type.")
  if (type %in% c("rstudent", "LOO-PIT")) {
    if (!missing(conditioning_depth)) .invalid("LOO-PIT has its own deletion target. Omit conditioning_depth.")
    return(unname(stats::rstudent(object, unit = unit)$z))
  }
  if (type == "rstandard") {
    return(unname(stats::rstandard(object, unit, conditioning_depth, max_samples)$z))
  }
  if (!type %in% c("outcome", "pearson")) .invalid("Unknown residual type.")
  if (!.estimate_family(a) && type == "pearson") .unsupported("Pearson residuals for count models")
  component <- switch(conditioning_depth, marginal = "fixed", cluster = "cluster", estimate = "all")
  location <- .blup_draws(a, bias_adjusted, component)
  error <- sweep(-location, 2L, a$y, "+")
  if (type == "outcome") return(unname(colMeans(error)))
  .require_gls(a)
  rows <- .diagnostic_rows(a, max_samples, TRUE)
  variance <- matrix(diag(.sampling_cov(a)), nrow = length(rows), ncol = length(a$y), byrow = TRUE)
  if (conditioning_depth != "estimate") {
    if (!is.null(a$V)) {
      variance <- variance + .row_scale(a)[rows, , drop = FALSE]^2
    } else {
      tau2 <- .tau_draws(a)[rows, , drop = FALSE]^2
      if (conditioning_depth == "cluster") tau2 <- tau2 * (1 - a$draws[rows, "rho"])
      variance <- variance + tau2
    }
  }
  if (any(variance <= 0)) .unsupported("Pearson residuals with zero observation variance")
  unname(colMeans(error[rows, , drop = FALSE] / sqrt(variance)))
}

# See `.deletion_moments()` for the normalized weights.
.deletion_weights <- function(model, a) {
  if (is.null(a$results[["loo"]])) .invalid("Call add_loo() for this fit before deletion diagnostics.")
  w <- loo_weights(model, unit = "estimate")
  if (!is.numeric(w) || !is.matrix(w) || !identical(dim(w), c(nrow(a$draws), length(a$y))) ||
      any(!is.finite(w) | w < 0) || any(abs(colSums(w) - 1) > 1e-8)) {
    .invalid("The cached importance weights do not match this posterior.")
  }
  w
}

# Probability of [lo, hi] under the standard Gaussian. Subtract on the side
# with the smaller CDF and retain the log for both PIT tails.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Gaussian interval log probability
#'
#' Used in selected prediction and joint simulation.
#'
#' @section Model and estimand of a normal interval:
#' For \eqn{Z\sim N(0,1)} return \eqn{\log P(l<Z<h)}.
#'
#' @section Derivation:
#' Reflect to \eqn{(-h,-l)} when \eqn{l>0}, then factor the larger CDF out
#' of the difference to obtain \eqn{b+\log[-\mathrm{expm1}(a-b)]} for
#' larger and smaller log CDFs \eqn{b} and \eqn{a}.
#'
#' @section What must not change:
#' Empty intervals have log mass \eqn{-\infty}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-selected-joint-rng.R`
#'
#' @param lo,hi Standardized bounds.
#' @return A vector of log probabilities.
#' @noRd
.log_interval_mass <- function(lo, hi) {
  valid <- lo < hi
  reverse <- lo > 0
  bigger <- stats::pnorm(ifelse(reverse, -lo, hi), log.p = TRUE)
  smaller <- stats::pnorm(ifelse(reverse, -hi, lo), log.p = TRUE)
  ans <- rep(-Inf, length(lo))
  ans[valid] <- bigger[valid] + log(-expm1(smaller[valid] - bigger[valid]))
  ans
}

# See `.studentized()` for sums of predictive tail probabilities.
.log_total <- function(x) {
  largest <- max(x)
  if (largest == -Inf) return(-Inf)
  largest + log(sum(exp(x - largest)))
}

# Evaluate the selected moments and both PIT tails from one interval law.
# See `.studentized()` for the conditional publication law.
.selected_predictive <- function(a, i, mu, sigma, weights, conditional_weights = NULL) {
  sign <- a$bias$sign
  if (is.null(conditional_weights)) {
    ids <- sprintf("omega[%d]", seq_len(length(a$bias$z) - 1L))
    conditional_weights <- a$draws[, ids, drop = FALSE]
  }
  step <- .selection_step(sign * mu, sigma, a$se[i] * a$bias$z, conditional_weights, sign * a$y[i])
  if (any(!is.finite(step$variance) | step$variance <= 0)) .unsupported("Unresolved selection variance")
  log_weights <- log(weights) - step$log_mass
  lower <- .log_total(log_weights + step$lower)
  upper <- .log_total(log_weights + step$upper)
  list(lower = if (sign == 1) lower else upper, upper = if (sign == 1) upper else lower,
       mean = sign * step$mean, variance = step$variance)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Leave-one-out predictive residuals
#'
#' `rstudent.brma()` and `influence.brma()` use estimate deletion.
#'
#' @section Model and estimand of the predictive probability transform:
#' For draw \eqn{s} let \eqn{F_s} be the observation CDF given the retained
#' data and context for estimate \eqn{i}, with moments \eqn{m_s,v_s}.
#' With normalized deletion `weights` \eqn{w_s} approximate the predictive
#' law by \eqn{F=\sum_s w_s F_s}. Report the residual from its mean, its SD
#' and \eqn{z=\Phi^{-1}(F(y_i))}.
#'
#' @section Derivation:
#' 1. `.loo_predictive_normal()` supplies Gaussian deletion moments or
#'    integrated tails. For counts use the descriptive normal approximation
#'    with fitted cluster shift and variance \eqn{se_i^2+\tau_{si,\mathrm{within}}^2}.
#' 2. For step selection, orient \eqn{t=b y} with direction \eqn{b=\pm1}.
#'    `.selection_step()` integrates the density proportional to
#'    \eqn{h_s(t)=\omega_{sj}N(t;b\mu_s,\sigma_s^2)} in interval \eqn{j},
#'    with cutpoints `se` times the declared z boundaries. Divide tail
#'    integrals by \eqn{\int h_s(t)dt} via `log_mass`. Reflect the mean and
#'    exchange the tails for negative direction. Use supplied conditional
#'    weights when the other outcomes affect the event.
#' 3. For each tail probability \eqn{p_s} compute `.log_total()` of
#'    \eqn{\log w_s+\log p_s} by subtracting the maximum before exponentiating.
#'    Use the smaller tail, negating the quantile for the upper tail.
#' 4. Total expectation and variance give
#'    \deqn{c=m_1+\sum_s w_s(m_s-m_1),\qquad \mathrm{se}^2=\sum_s w_s[v_s+(m_s-c)^2].}
#'    `resid` is \eqn{y_i-c}.
#'
#' @section What must not change:
#' Use unpowered observation tails and moments. The ratio of residual to
#' predictive SD need not equal the normal quantile.
#'
#' @section Decisions:
#' `decision-rationale.md`
#'
#' @section Checks:
#' * `tests/testthat/test-influence.R`
#'
#' @param a Prepared analysis.
#' @param weights Draw by estimate PSIS weights.
#' @return Residual, predictive SD and normal quantile per estimate.
#' @noRd
.studentized <- function(a, weights) {
  if (!.estimate_family(a)) {
    message("Count-model LOO-PIT uses a descriptive normal approximation on the effect-size scale.")
    tau <- .tau_draws(a)
    center <- .cluster_location(a, a$draws, .location(a), tau)
    moments <- list(mean = center, variance = sweep(.within(a, a$draws, tau)^2, 2L, a$se^2, "+"))
  } else moments <- .loo_predictive_normal(a)
  integrated <- isTRUE(moments$integrated)
  values <- t(vapply(seq_along(a$y), function(i) {
    mu <- moments$mean[, i]
    variance <- moments$variance[, i]
    if (any(!is.finite(variance) | variance <= 0)) .unsupported("A nonpositive predictive variance")
    sigma <- sqrt(variance)
    w <- weights[, i]
    if (integrated) {
      lo <- .log_total(log(w) + moments$log_lower[, i])
      hi <- .log_total(log(w) + moments$log_upper[, i])
    } else if (.selected(a) && !a$bias$exempt[i]) {
      selected <- .selected_predictive(a, i, mu, sigma, w, moments$conditional_weights[[i]])
      lo <- selected$lower
      hi <- selected$upper
      mu <- selected$mean
      variance <- selected$variance
    } else {
      z <- (a$y[i] - mu) / sigma
      lo <- .log_total(log(w) + stats::pnorm(z, log.p = TRUE))
      hi <- .log_total(log(w) + stats::pnorm(-z, log.p = TRUE))
    }
    if (!is.finite(min(lo, hi))) .unsupported("An unresolved predictive tail")
    z <- if (lo <= hi) stats::qnorm(lo, log.p = TRUE) else -stats::qnorm(hi, log.p = TRUE)
    center <- mu[1L] + sum(w * (mu - mu[1L]))
    c(resid = a$y[i] - center, se = sqrt(sum(w * (variance + (mu - center)^2))), z = z)
  }, numeric(3)))
  dimnames(values) <- list(.study_names(a), c("resid", "se", "z"))
  as.data.frame(values)
}

# See `.studentized()` for the predictive quantile.
rstudent.brma <- function(model, unit = "estimate", conditioning_depth = "marginal", ...) {
  a <- .analysis(model)
  .no_dots(...)
  if (unit != "estimate") .unsupported("A multivariate PIT for cluster deletion")
  if (!missing(conditioning_depth)) .invalid("LOO-PIT has its own deletion target. Omit conditioning_depth.")
  .studentized(a, .deletion_weights(model, a))
}

# Work in centered dimensionless coordinates throughout. The ML denominator
# for a deletion differs from the sample covariance in Cook's distance.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Posterior changes after deleting one estimate
#'
#' Provides standardized changes for `.dfbetas_table()` and `.dffits_value()`,
#' and the vector shift for `.cook_value()`.
#'
#' @section Model and estimand of deleted means and standardized shifts:
#' Draws `X` represent the full posterior of quantities \eqn{x_j}.
#' For deletion \eqn{i} let \eqn{w_s} be column \eqn{i} of normalized PSIS weights
#' from `.psis_result()`. Estimate \eqn{E_{-i}x_j} and
#' \eqn{(E x_j-E_{-i}x_j)/\sqrt{\mathrm{Var}_{-i}(x_j)}}.
#' DFBETAS uses coefficient or random-effect draws. DFFITS uses the
#' matching entry \eqn{j=i} of fitted fixed locations including bias shifts.
#'
#' @section Derivation:
#' 1. Center each column at its full mean \eqn{c} and divide by its maximum
#'    absolute deviation \eqn{r} (one if constant), giving `Z`.
#' 2. With `deleted` \eqn{d=\sum_s w_s Z_s}, the original mean estimate is
#'    \eqn{c+rd} and the rescaled full minus deleted change `delta` is \eqn{-d}.
#' 3. Expanding the weighted second central moment gives
#'    \deqn{\sum_s w_s(Z_s-d)^2=\sum_s w_s Z_s^2-d^2(2-\sum_s w_s).}
#'    Take the nonnegative square root for `sd`. The common scale
#'    cancels from `delta` divided by `sd`.
#'
#' @section What must not change:
#' Zero deleted SD leaves the ratio undefined. Use posterior probability
#' weights without a sample variance correction.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-influence.R`
#' * `tests/testthat/test-maths-m1.R`
#'
#' @param X Draw by quantity matrix.
#' @param w Draw by deletion matrix.
#' @return Scaled draws, shifts, deleted SDs, constant flags and original deleted means.
#' @noRd
.deletion_moments <- function(X, w) {
  center <- colMeans(X)
  centered <- sweep(X, 2L, center, "-")
  spread <- apply(abs(centered), 2L, max)
  constant <- spread == 0
  spread[constant] <- 1
  Z <- sweep(centered, 2L, spread, "/")
  deleted <- crossprod(w, Z)
  # The posterior mean is the origin, so little cancels in this difference.
  variance <- pmax(crossprod(w, Z^2) - deleted^2 * (2 - colSums(w)), 0)
  list(values = Z, delta = -deleted, sd = sqrt(variance), constant = constant,
       estimates = sweep(sweep(deleted, 2L, spread, "*"), 2L, center, "+"))
}

# See `.deletion_moments()` for fitted location shifts.
.location_moments <- function(a, weights) {
  .require_gls(a)
  .deletion_moments(.observed_location(a, .location(a)), weights)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Cook's distance for fixed locations
#'
#' Used by `cooks.distance.brma()` and `influence.brma()`.
#'
#' @section Model and estimand of Cook's distance:
#' For fixed location draws \eqn{\mu}, full posterior covariance \eqn{V_\mu}
#' and \eqn{\Delta_i=E\mu-E_{-i}\mu}, report
#' \eqn{D_i=\Delta_i^\top V_\mu^+\Delta_i}, using the inverse on the supported span.
#'
#' @section Derivation:
#' 1. `.deletion_moments()` applies the same invertible diagonal change
#'    to draws and shifts. For \eqn{V=LL^\top} with full column rank and
#'    \eqn{\Delta=Lh}, the quadratic equals \eqn{h^\top h} in either basis.
#' 2. Form `spread` with sample denominator \eqn{S-1} for \eqn{S} draws.
#'    In its eigenbasis `shift` gives coordinates \eqn{u_j}. Sum
#'    \eqn{\sum_j u_j^2/\lambda_j} over eigenvalues exceeding
#'    \eqn{\lambda_{\max}\sqrt{\epsilon}} in the scaled basis.
#'
#' @section What must not change:
#' Keep the full posterior covariance and do not divide by design rank.
#' An empty span gives zero.
#'
#' @section Decisions:
#' `decision-rationale.md`
#'
#' @section Checks:
#' * `tests/testthat/test-influence.R`
#' * `tests/testthat/test-maths-m1.R`
#'
#' @param moments Scaled location draws and deletion shifts.
#' @param labels Estimate names.
#' @return A named vector of distances.
#' @noRd
.cook_value <- function(moments, labels) {
  spread <- stats::cov(moments$values)
  eig <- eigen(spread, symmetric = TRUE)
  retain <- eig$values > max(eig$values) * sqrt(.Machine$double.eps)
  if (!any(retain)) return(stats::setNames(numeric(length(labels)), labels))
  shift <- moments$delta %*% eig$vectors[, retain, drop = FALSE]
  stats::setNames(rowSums(sweep(shift^2, 2L, eig$values[retain], "/")), labels)
}

# See `.deletion_moments()` for DFFITS.
.dffits_value <- function(moments, labels) {
  sd <- diag(moments$sd)
  stats::setNames(ifelse(sd == 0, NA_real_, diag(moments$delta) / sd), labels)
}

# See `.cook_value()`.
cooks.distance.brma <- function(model, ...) {
  a <- .analysis(model)
  .no_dots(...)
  .cook_value(.location_moments(a, .deletion_weights(model, a)), .study_names(a))
}

# See `.deletion_moments()` for DFFITS.
dffits.brma <- function(model, ...) {
  a <- .analysis(model)
  .no_dots(...)
  .dffits_value(.location_moments(a, .deletion_weights(model, a)), .study_names(a))
}

.named_coefficient_matrix <- function(blocks) {
  do.call(cbind, unname(lapply(blocks, function(x) {
    colnames(x$values) <- x$labels
    x$values
  })))
}

# See `.coefficient_block()` for the population of random-effect draws.
.influence_random <- function(a, parameter, standardized) {
  X <- .random_quantities(a, standardized)
  if (!is.null(parameter)) {
    if (!is.character(parameter) || length(parameter) != 1L || is.na(parameter)) {
      .invalid("Select a single random-effect quantity.")
    }
    parameter <- sub("^[(]mu[)] ", "", parameter)
    if (parameter == "rho" && !is.null(a$mv$structure$cor_id)) parameter <- a$mv$structure$cor_label
    if (!parameter %in% colnames(X)) .invalid("Unknown random-effect quantity.")
    X <- X[, parameter, drop = FALSE]
  }
  labels <- paste0("(mu) ", colnames(X))
  share <- startsWith(colnames(X), "tau2_prop(")
  colnames(X) <- labels
  n <- colSums(is.finite(X))
  omit <- n < nrow(X) & share & is.null(parameter)
  incomplete <- n < nrow(X) & !omit
  describe <- function(i) paste0("'", labels[i], "' (", n[i], " of ", nrow(X), " posterior draws defined)")
  if (any(incomplete)) {
    stop(errorCondition(paste("Cannot estimate deletion effects for",
                              paste(describe(incomplete), collapse = ", ")),
                        class = "RoBMA_influence_undefined_quantity", parameters = labels[incomplete],
                        n_defined = n[incomplete], call = NULL))
  }
  if (any(omit)) {
    X <- X[, !omit, drop = FALSE]
    attr(X, "note") <- paste("Undefined variance shares omitted:", paste(describe(omit), collapse = ", "))
  }
  X
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Coordinates of posterior influence diagnostics
#'
#' Prepares the columns for `.dfbetas_table()` and `.covratio_values()`.
#'
#' @section Model and estimand of the coefficient population:
#' For posterior parameter \eqn{\theta} each column is a requested quantity
#' \eqn{g_j(\theta)} on the chosen design scale. Full and deleted summaries
#' use the same function and the same draw support.
#'
#' @section Derivation:
#' 1. For location coefficients take fitted inputs or ask
#'    `BayesTools::bt_basis_inputs()` for original coordinates using
#'    the fitted model and draws. Display blocks handle level contrasts
#'    and bias parameters.
#' 2. For an SD root \eqn{t} and log slopes \eqn{\gamma}, `BayesTools::bt_basis()`
#'    supplies the design's coefficient map \eqn{B}. In the unexpanded original
#'    basis set \eqn{a=B(0,\gamma^\top)^\top} and return
#'    \eqn{(t\exp a_1,a_2,\ldots)}. Zero SD remains zero.
#'    For explicit plans, the unexpanded scale block keeps only the
#'    first SD per multi-SD root and the empty expanded block causes
#'    default scale DFBETAS to fail.
#' 3. For random effects take `.random_quantities()` in the requested basis.
#'    Require a defined column for every draw. Unrequested incomplete shares
#'    can be omitted from the collection with a note.
#'
#' @section What must not change:
#' Transform before averaging. A missing variance share does not represent zero.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-influence.R`
#'
#' @param model,a Fit and analysis.
#' @param type Requested block.
#' @param standardized Whether to keep the standardized predictor basis.
#' @param transform_factors Whether to expand factor effects.
#' @param parameter Optional random quantity.
#' @return Draw by quantity matrix.
#' @noRd
.coefficient_block <- function(model, a, type, standardized, transform_factors, parameter = NULL) {
  if (type == "random") return(.influence_random(a, parameter, standardized))
  if (!is.null(parameter)) .invalid("Use parameter only with the random component.")
  if (type == "bias") {
    if (is.null(a$bias)) .invalid("No publication-bias coefficients were fitted.")
    return(.named_coefficient_matrix(.bias_blocks(a)))
  }
  if (type == "scale") {
    if (!is.null(a$component_scale)) {
      if (transform_factors) return(.named_coefficient_matrix(.component_scale_display(a, standardized)))
      pieces <- lapply(a$component_scale$roots, function(root) {
        values <- a$draws[, c(root$id, root$ids), drop = FALSE]
        if (standardized) return(values)
        sd <- values[, 1L]
        values[, 1L] <- 0
        raw <- values %*% t(BayesTools::bt_basis(root$design))
        raw[sd == 0, 1L] <- 0
        raw[, 1L] <- sd * exp(raw[, 1L])
        colnames(raw)[1L] <- root$id
        if (any(!is.finite(raw))) .unsupported("Component scales outside representable range")
        raw
      })
      return(do.call(cbind, unname(pieces)))
    }
    if (is.null(a$scale)) return(a$draws[, "tau", drop = FALSE])
    if (transform_factors) return(.named_coefficient_matrix(.scale_display(a, standardized)))
    out <- .scale_coordinates(a, standardized)
    colnames(out)[1L] <- "exp(intercept)"
    return(out)
  }
  if (!type %in% c("mods", "location")) .invalid("Select a location, scale, bias or random component.")
  if (!transform_factors) {
    out <- a$draws[, a$design$ids, drop = FALSE]
    if (!standardized) {
      original <- BayesTools::bt_basis_inputs(a$fit$model, a$draws)
      out <- original[, a$design$ids, drop = FALSE]
    }
    return(out)
  }
  .named_coefficient_matrix(lapply(unique(a$design$terms), function(key) {
    .display(model, key, standardized = standardized)
  }))
}

# See `.deletion_moments()` for DFBETAS and deleted means.
.dfbetas_table <- function(X, w, labels, return_loo_estimates = FALSE) {
  m <- .deletion_moments(X, w)
  values <- if (return_loo_estimates) m$estimates else m$delta / m$sd
  undefined <- m$sd == 0
  if (!return_loo_estimates) values[undefined] <- NaN
  dimnames(values) <- list(labels, colnames(X))
  out <- as.data.frame(values, optional = TRUE)
  if (!return_loo_estimates) {
    class(out) <- c("dfbetas.brma", "data.frame")
    if (any(undefined)) attr(out, "note") <- paste("Zero deletion SD gives undefined DFBETAS for",
                                                  paste(colnames(X)[colSums(undefined) > 0], collapse = ", "))
  }
  out
}

# See `.deletion_moments()` and `.coefficient_block()`.
dfbetas.brma <- function(model, type = "mods", standardized_coefficients = FALSE,
                         transform_factors = TRUE, return_loo_estimates = FALSE,
                         component = NULL, parameter = NULL, ...) {
  a <- .analysis(model)
  .no_dots(...)
  if (!is.null(component) && !missing(type)) .invalid("Choose either type or component.")
  if (!is.null(component)) type <- component
  X <- .coefficient_block(model, a, type, .flag(standardized_coefficients, "standardized_coefficients"),
                          .flag(transform_factors, "transform_factors"), parameter)
  out <- .dfbetas_table(X, .deletion_weights(model, a), .study_names(a),
                        .flag(return_loo_estimates, "return_loo_estimates"))
  notes <- c(attr(X, "note"), attr(out, "note"))
  if (length(notes)) attr(out, "note") <- paste(notes, collapse = " ")
  out
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Change in posterior covariance determinant
#'
#' `covratio.brma()` and `influence.brma()` compare unexpanded coordinates.
#'
#' @section Model and estimand of COVRATIO:
#' For the varying columns of `X` let \eqn{V(p)} be the posterior covariance
#' under draw probabilities \eqn{p}. For each deletion column \eqn{w_i} of `w`
#' return \eqn{|V(w_i)|/|V(1/S)|} for \eqn{S} draws.
#'
#' @section Derivation:
#' 1. Remove constant columns. Center and rescale each remaining column
#'    once. The common squared determinant of that transformation cancels.
#' 2. Center again at the weighted mean and multiply rows by \eqn{\sqrt{p_s}}.
#'    With QR factorization \eqn{QR} the covariance is \eqn{R^\top R}, so `volume`
#'    is \eqn{2\sum_j\log|R_{jj}|}.
#' 3. Exponentiate the deleted log volume minus `reference`.
#'
#' @section What must not change:
#' Empty or singular covariances yield undefined ratios. Do not expand
#' a factor into linearly dependent columns.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-influence.R`
#' * `tests/testthat/test-maths-m1.R`
#'
#' @param X Posterior draws of fitted coordinates.
#' @param w Normalized PSIS weights.
#' @param labels Names of deleted estimates.
#' @return Named covariance ratios with notes on unavailable values.
#' @noRd
.covratio_values <- function(X, w, labels) {
  # Covariance determinant ratios are invariant to a common invertible
  # reparameterization. Use unexpanded fitted coordinates, never redundant
  # centered factor levels. A singular estimated determinant remains missing.
  constant <- vapply(seq_len(ncol(X)), function(j) all(X[, j] == X[1L, j]), logical(1))
  values <- rep(NaN, length(labels))
  if (!all(constant)) {
    X <- X[, !constant, drop = FALSE]
    X <- sweep(X, 2L, colMeans(X), "-")
    X <- sweep(X, 2L, apply(abs(X), 2L, max), "/")
    volume <- function(weight) {
      R <- qr(sqrt(weight) * sweep(X, 2L, as.numeric(crossprod(weight, X)), "-"), tol = 1e-12)
      if (R$rank < ncol(X)) return(NaN)
      2 * sum(log(abs(diag(qr.R(R)))))
    }
    reference <- volume(rep(1 / nrow(X), nrow(X)))
    if (is.finite(reference)) values <- exp(apply(w, 2L, volume) - reference)
  }
  notes <- c(if (any(constant)) "Constant coordinates were omitted from the covariance ratio.",
             if (any(!is.finite(values))) "The covariance determinant ratio is undefined for a singular posterior.")
  structure(values, names = labels, class = c("covratio.brma", "numeric"),
            note = if (length(notes)) paste(notes, collapse = " "))
}

# See `.covratio_values()`.
covratio.brma <- function(model, type = "mods", component = NULL, parameter = NULL, ...) {
  a <- .analysis(model)
  .no_dots(...)
  if (!is.null(component) && !missing(type)) .invalid("Choose either type or component.")
  if (!is.null(component)) type <- component
  if (type == "bias") .unsupported("Covariance ratios for bias components")
  if (type == "random" && is.null(parameter)) .invalid("Select one random effect for COVRATIO.")
  X <- .coefficient_block(model, a, type, type != "random", FALSE, parameter)
  .covratio_values(X, .deletion_weights(model, a), .study_names(a))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Influence table and remaining heterogeneity
#'
#' Combines `.studentized()`, `.cook_value()`, `.deletion_moments()`,
#' `.covratio_values()` and `.gls_geometry()` where available.
#'
#' @section Model and estimand of deleted heterogeneity:
#' For fits without known V, `tau.del` estimates the deleted posterior
#' mean of the RMS total SD on the remaining design \eqn{A_i}.
#'
#' @section Derivation:
#' Take the root within each draw and average with its deletion weights,
#' \deqn{\sum_s w_{si}\sqrt{|A_i|^{-1}\sum_{j\in A_i}\tau_{sj}^2}.}
#'
#' @section What must not change:
#' Not stated for an empty design. After deletion of the sole row the
#' RMS is undefined and the code averages its original SD with deletion weights.
#'
#' @section Decisions:
#' `decision-rationale.md`
#'
#' @section Checks:
#' * `tests/testthat/test-influence.R`
#'
#' @param model Fitted analysis with estimate LOO.
#' @param ... Unused.
#' @return Influence statistics and DFBETAS by estimate.
#' @noRd
influence.brma <- function(model, ...) {
  a <- .analysis(model)
  .no_dots(...)
  w <- .deletion_weights(model, a)
  studies <- .study_names(a)
  student <- .studentized(a, w)
  table <- data.frame(rstudent = student$z, row.names = studies)
  if (.estimate_family(a) && !.selected(a)) {
    m <- .location_moments(a, w)
    table$dffits <- .dffits_value(m, studies)
    table$cook.d <- .cook_value(m, studies)
  }
  ratio <- .covratio_values(.coefficient_block(model, a, "mods", TRUE, FALSE), w, studies)
  table$cov.r <- as.numeric(ratio)
  if (is.null(a$V)) {
    tau <- .tau_draws(a)
    k <- ncol(tau)
    table$tau.del <- vapply(seq_len(k), function(j) {
      remaining <- if (k == 1L) tau else tau[, -j, drop = FALSE]
      sum(w[, j] * sqrt(rowMeans(remaining^2)))
    }, numeric(1L))
  }
  if (.estimate_family(a) && !.selected(a)) table$hat <- stats::hatvalues(model)
  shifts <- .dfbetas_table(.coefficient_block(model, a, "mods", FALSE, TRUE), w, studies)
  notes <- c(attr(ratio, "note"), attr(shifts, "note"))
  structure(list(inf = table, dfbs = shifts), class = "infl.brma",
            note = if (length(notes)) paste(notes, collapse = " "))
}

# Resolve the spans on the original design. A nonsingular change of metric
# cannot make an exactly aliased term identifiable.
# See `.vif_draws()` for term and nuisance spans.
.vif_plan <- function(X, groups) {
  rank <- function(x) if (ncol(x)) qr(x, tol = 1e-12)$rank else 0L
  intercept <- groups == "intercept"
  keys <- setdiff(unique(groups), "intercept")
  full <- rank(X)
  lapply(keys, function(key) {
    hit <- groups == key
    base <- which(intercept)
    own <- c(base, which(hit))
    if (rank(X[, own, drop = FALSE]) < length(own)) {
      stop(errorCondition(paste("The term", key, "has no full-rank design after accounting for the intercept."),
                          class = "RoBMA_vif_unavailable", call = NULL))
    }
    nuisance <- which(!hit)
    if (length(nuisance)) {
      q <- qr(X[, nuisance, drop = FALSE], tol = 1e-12)
      nuisance <- nuisance[q$pivot[seq_len(q$rank)]]
    }
    list(key = key, selected = which(hit), intercept = base, others = nuisance,
         aliased = full < length(nuisance) + sum(hit))
  })
}

# Whiten the design with the marginal precision of each draw. Compare the
# residual volumes of a term after removing only the intercept, then all other
# columns. Squared volume ratios give Fox's determinant GVIF.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Generalized variance inflation by posterior draw
#'
#' `vif.brma()` summarizes the fitted GLS design of each model member.
#'
#' @section Model and estimand of term inflation:
#' With fitting precision \eqn{P=R^\top R} from `.gls_geometry()`, let
#' \eqn{T} be a term's whitened columns, \eqn{I} the estimated intercept span
#' and \eqn{N} the span of all other whitened columns including \eqn{I}.
#' For orthogonal projector \eqn{\Pi_A} define \eqn{G_A=T^\top(1-\Pi_A)T},
#' where \eqn{1} denotes the identity. Report the posterior means of
#' \eqn{|G_I|/|G_N|} and its \eqn{1/(2d)} power separately for a term of \eqn{d}
#' columns. `.design_classes()` retains all fitted moderators even when
#' their inclusion gates are closed. PET and PEESE enter only their own
#' classes, so their averages condition on class membership.
#'
#' @section Derivation:
#' 1. `.vif_plan()` finds independent nuisance columns before whitening.
#'    Omit an intercept fixed at zero with no null prior. Rank loss within
#'    the term given the intercept makes the diagnostic unavailable.
#'    Shared directions with other terms give infinite inflation.
#' 2. Eliminating nuisance coefficients from the GLS normal equations
#'    leaves information \eqn{G_N}, so the determinant of coefficient covariance
#'    grows by \eqn{|G_I|/|G_N|}. `rm_mv_vif()` uses the selected, intercept
#'    and other columns with the draw's covariance. Equal spans give one.
#' 3. `vif.brma()` computes `adjusted` before averaging and takes requested
#'    quantiles of `gvif`. The optional Pearson correlation of displayed
#'    location draws uses the full posterior separately.
#'
#' @section What must not change:
#' Keep infinite values. Exclude draws without the relevant bias column
#' only from summaries of that column.
#'
#' @section Decisions:
#' `decision-rationale.md`
#'
#' @section Checks:
#' * `tests/testthat/test-influence.R`
#'
#' @param a Prepared analysis.
#' @param rows Selected draws in this member class.
#' @param X Original design.
#' @param plan Term indices and ranks.
#' @return Draw by term matrix of generalized inflation factors.
#' @noRd
.vif_draws <- function(a, rows, X, plan) {
  value <- vapply(plan, function(item) {
    if (item$aliased) Inf else if (setequal(item$intercept, item$others)) 1 else NA_real_
  }, numeric(1L))
  out <- matrix(value, length(rows), length(plan), byrow = TRUE)
  open <- which(is.na(value))
  if (!length(open)) return(out)
  input <- .marginal_inputs(a)
  storage.mode(X) <- "double"
  columns <- lapply(plan[open], function(item) lapply(item[c("selected", "intercept", "others")], as.integer))
  gvif <- .Call(C_rm_mv_vif, input$V, input$kernels, input$weights, .prediction_scales(a), input$owner,
                input$partition, X, as.integer(rows), columns)
  if (is.list(gvif)) {
    if (identical(gvif$error, "precision")) .precision_unavailable(gvif$draw, gvif$value)
    stop(errorCondition("A whitened design lost numerical rank.", class = "RoBMA_vif_unavailable", call = NULL))
  }
  if (any(!is.finite(gvif))) .unsupported("A generalized VIF outside numerical range")
  out[, open] <- gvif
  out
}

# See `.vif_draws()` for both posterior averages.
vif.brma <- function(object, posterior_correlation = TRUE, max_samples = Inf, ...,
                     probs = NULL, include_samples = FALSE) {
  a <- .analysis(object)
  .no_dots(...)
  .flag(posterior_correlation, "posterior_correlation")
  .flag(include_samples, "include_samples")
  if (!is.null(probs)) .estimate_probs(probs)
  if (!a$has_mods) .invalid("VIF requires moderators.")
  rows <- .diagnostic_rows(a, max_samples)
  classes <- .design_classes(a, rows, omit_fixed_intercept = TRUE)
  bias <- intersect(c("PET", "PEESE"), a$bias$kind)
  names <- c(setdiff(unique(a$design$terms), "intercept"), bias)
  df <- vapply(names, function(key) if (key %in% bias) 1L else sum(a$design$terms == key), integer(1L))
  gvif <- matrix(NA_real_, length(rows), length(names), dimnames = list(NULL, names))
  for (group in classes) {
    plan <- .vif_plan(group$X, group$terms)
    keys <- vapply(plan, `[[`, character(1L), "key")
    gvif[group$index, keys] <- .vif_draws(a, rows[group$index], group$X, plan)
  }
  adjusted <- sweep(gvif, 2L, 1 / (2 * df), "^")
  reduce <- function(values, fun) {
    vapply(seq_len(ncol(values)), function(i) {
      present <- !is.na(values[, i])
      if (!any(present)) return(NA_real_)
      fun(values[present, i])
    }, numeric(1L))
  }
  table <- data.frame(term = names, df = unname(df), GVIF = reduce(gvif, mean),
                      "GVIF^(1/(2*df))" = reduce(adjusted, mean), check.names = FALSE)
  for (p in probs) table[[paste0("CI_", p)]] <- reduce(gvif, function(x) stats::quantile(x, p, names = FALSE))
  correlation <- NULL
  if (posterior_correlation) {
    X <- .coefficient_block(object, a, "mods", FALSE, TRUE)
    if (ncol(X) > 1L) correlation <- stats::cor(X)
  }
  out <- list(vif = table, posterior_correlation = correlation)
  if (include_samples) {
    out$samples <- data.frame(draw = rep(rows, nrow(table)),
      term_index = rep(seq_len(nrow(table)), each = length(rows)),
      term = rep(names, each = length(rows)), df = rep(unname(df), each = length(rows)),
      GVIF = as.numeric(gvif), "GVIF^(1/(2*df))" = as.numeric(adjusted), check.names = FALSE)
  }
  structure(out, class = "vif.brma")
}

.stack_diagnostic_frames <- function(tables, row.names) {
  columns <- unique(unlist(lapply(tables, names), use.names = FALSE))
  align <- function(x) {
    for (name in setdiff(columns, names(x))) x[[name]] <- NA_real_
    x[, columns, drop = FALSE]
  }
  result <- do.call(rbind, unname(lapply(tables, align)))
  rownames(result) <- row.names
  result
}

.diagnostic_frame <- function(x, tag, labels, row.names = NULL, stringsAsFactors = FALSE) {
  data.frame(component = tag, parameter = labels, x, row.names = row.names, check.names = FALSE,
             stringsAsFactors = stringsAsFactors)
}

as.data.frame.dfbetas.brma <- function(x, row.names = NULL, optional = FALSE,
                                        stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  class(x) <- "data.frame"
  .diagnostic_frame(x, "dfbetas", rownames(x), row.names, stringsAsFactors)
}

as.data.frame.covratio.brma <- function(x, row.names = NULL, optional = FALSE,
                                         stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  .diagnostic_frame(data.frame(value = as.numeric(x)), "covratio", names(x), row.names, stringsAsFactors)
}

as.data.frame.infl.brma <- function(x, row.names = NULL, optional = FALSE,
                                     stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  .stack_diagnostic_frames(list(
    .diagnostic_frame(x$inf, "influence", rownames(x$inf), stringsAsFactors = stringsAsFactors),
    as.data.frame(x$dfbs, stringsAsFactors = stringsAsFactors)
  ), row.names)
}

as.data.frame.vif.brma <- function(x, row.names = NULL, optional = FALSE,
                                    stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  table <- x$vif
  labels <- table$term
  table$term <- NULL
  if (all(table$df == 1L)) {
    table <- table[, c("GVIF", grep("^CI_", names(table), value = TRUE)), drop = FALSE]
    names(table)[1L] <- "VIF"
  }
  tables <- list(.diagnostic_frame(table, "vif", labels, stringsAsFactors = stringsAsFactors))
  R <- x$posterior_correlation
  if (!is.null(R)) tables[[2L]] <- .diagnostic_frame(R, "posterior correlation", rownames(R),
                                                    stringsAsFactors = stringsAsFactors)
  .stack_diagnostic_frames(tables, row.names)
}

print.dfbetas.brma <- function(x, digits = 3L, ...) {
  digits <- .validate_digits(digits)
  dots <- .check_print_dots(list(...), extra_display = "scientific")
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  tab <- as.data.frame(unclass(x), row.names = rownames(x), check.names = FALSE)
  display <- .format_plain_df(tab, digits = digits, na = na_str)
  .print_formatted_table(display, default_row_names = TRUE, dots = dots)
  if (!is.null(attr(x, "note"))) cat(attr(x, "note"), "\n", sep = "")
  invisible(x)
}

print.covratio.brma <- function(x, digits = 3L, ...) {
  digits <- .validate_digits(digits)
  dots <- .check_print_dots(list(...), extra_display = "scientific")
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  dots$row.names <- NULL
  dots$scientific <- NULL
  if (is.null(dots$quote)) dots$quote <- FALSE
  if (is.null(dots$right)) dots$right <- TRUE
  vals <- stats::setNames(.format_numeric_vec(as.numeric(x), digits = digits, na = na_str), names(x))
  do.call(print, c(list(vals), dots))
  if (!is.null(attr(x, "note"))) cat(attr(x, "note"), "\n", sep = "")
  invisible(x)
}

print.infl.brma <- function(x, digits = 3, ...) {
  digits <- .validate_digits(digits)
  dots <- .check_print_dots(list(...), extra_display = "scientific")
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  inf_display <- .format_plain_df(x$inf, digits = digits, na = na_str)
  .print_formatted_table(inf_display, default_row_names = TRUE, dots = dots)
  do.call(print, c(list(x$dfbs, digits = digits), dots))
  invisible(x)
}

print.vif.brma <- function(x, digits = 3, ...) {
  digits <- .validate_digits(digits)
  dots <- .check_print_dots(list(...), extra_display = "scientific")
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  vif_display <- .format_plain_df(x$vif, digits = digits, na = na_str)
  .print_formatted_table(vif_display, default_row_names = TRUE, dots = dots)
  if (!is.null(x$posterior_correlation)) {
    mat <- x$posterior_correlation
    formatted <- matrix(.format_numeric_vec(as.numeric(mat), digits = digits, na = na_str),
                        nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
    mat_dots <- dots
    mat_dots$row.names <- NULL
    mat_dots$scientific <- NULL
    if (is.null(mat_dots$quote)) mat_dots$quote <- FALSE
    if (is.null(mat_dots$right)) mat_dots$right <- TRUE
    do.call(print, c(list(formatted), mat_dots))
  }
  invisible(x)
}
