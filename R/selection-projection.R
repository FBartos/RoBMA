# Project the complete event. Conditioning on a query fixes one outcome
# while retaining every sibling in the publication normalizer.
.selection_z_target <- function(a) {
  s <- a$selection
  list(fitted = if (any(s$best)) "best" else "product",
       publication_groups = s$publication_groups, source_roles = s$source_roles,
       row_index = seq_along(a$y), sampling_structure =
         if (any(s$known[row(s$known) != col(s$known)] != 0)) "correlated" else "diagonal")
}

# See `.project_event()` for the model and derivation.
.projection_rule <- function(d, order, seed) {
  if (d == 0L) return(list(nodes = matrix(0, 0, 1), weights = 1))
  if (d == 1L) {
    rule <- .hermite_rule(order)
    return(list(nodes = matrix(rule[,1], 1L), weights = exp(rule[,2] + stats::dnorm(rule[,1], log = TRUE))))
  }
  # A separate shift for every axis. No interaction with the R RNG.
  primes <- integer()
  n <- 2L
  while (length(primes) < d) {
    if (!any(n %% primes == 0)) primes <- c(primes, n)
    n <- n + 1L
  }
  nodes <- matrix(0, d, order)
  for (j in seq_len(d)) {
    base <- primes[j]
    index <- seq_len(order)
    place <- 1
    while (any(index)) {
      place <- place / base
      nodes[j,] <- nodes[j,] + place * (index %% base)
      index <- index %/% base
    }
    nodes[j,] <- (nodes[j,] + sqrt(base) * (seed + .5)) %% 1
  }
  list(nodes = stats::qnorm(nodes), weights = rep(1/order, order))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Projecting a complete publication event onto one z score
#'
#' General Gaussian calculation used by `.project_part()` and `.selection_z_density()`.
#'
#' @section Model and estimand of a marginal selected z density:
#' Let \eqn{C\sim N(m,H)} be the context and \eqn{Y=C+U} with independent
#' \eqn{U\sim N(0,I)} before publication. Here \eqn{I} denotes the integrated
#' covariance. At each context the reporting weight \eqn{W} is the product
#' of eligible bin weights or of the weights at the smallest eligible p-value
#' per publication. Tilt the Gaussian law by \eqn{W(Y)/A(C)}, where
#' \eqn{A(c)=E[W(Y)|C=c]}. The target is the density of
#' \eqn{Z_i=Y_i/s_i} for original SE \eqn{s_i}, averaged over contexts.
#'
#' @section Derivation:
#' 1. Fix \eqn{y=s_i z} and \eqn{v=H_{ii}+I_{ii}}. The Gaussian base
#'    contributes `base` \eqn{=s_i\phi_v(y-m_i)} including the Jacobian,
#'    where \eqn{\phi_v} has variance \eqn{v}. Conditioning this base gives
#'    \deqn{f_i(z)=s_i\phi_v(y-m_i)E\left[\frac{E[W(Y)|C,Y_i=y]}{A(C)}\mid Y_i=y\right].}
#' 2. Since \eqn{\mathrm{Cov}(C,Y_i)=H_{\cdot i}}, Gaussian regression
#'    gives `center` and `residual` for the outer expectation:
#'    \deqn{C|Y_i=y\sim N(m+H_{\cdot i}(y-m_i)/v,\ H-H_{\cdot i}H_{i\cdot}/v).}
#'    Use the positive eigenvectors scaled by square roots of eigenvalues
#'    for `root`. `.projection_rule()` supplies a single point, Hermite
#'    nodes or shifted Halton points mapped through the normal quantile.
#' 3. At `context` \eqn{c}, regress \eqn{U} on \eqn{U_i}. With
#'    `ratio` \eqn{r=I_{\cdot i}/I_{ii}}, the numerator uses `candidate`
#'    \eqn{c+r(y-c_i)} and `conditional` \eqn{I-rr^\top I_{ii}}.
#'    When \eqn{I_{ii}=0}, the context already fixes that coordinate and
#'    \eqn{r=0}. At a cut, the code substitutes a bin representative only
#'    for the displayed coordinate, so a deterministic sibling tied at a
#'    cut can take its endpoint weight instead of the one-sided limit.
#' 4. Subtract the two `.selection_native()` log masses and exponentiate
#'    before averaging. A constant positive tilt leaves `base` unchanged.
#'    `.project_part()` tries `Projection::run()` via `rm_projection()` first and sums these row
#'    densities if the factor calculation is unavailable.
#'
#' @section What must not change:
#' Follow the conditional support to the requested side of a cut for all
#' tied coordinates. Keep selection on correlated siblings when the
#' query is exempt. A zero-weight query can still be
#' reported under best selection if a sibling wins.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-zplot.R`, `tests/testthat/test-maths-m3.R` and `maths/checks/selection-conditioning.wl`.
#'
#' @param args Publication parameters including mean, SEs, ranks and weights.
#' @param H,I Context and integrated covariance.
#' @param axis Local row to display.
#' @param z,side Grid and directions of approach at cutoffs.
#' @param control Integration settings.
#' @return One marginal density per grid point.
#' @noRd
.project_event <- function(args, H, I, axis, z, side, control) {
  # c denotes retained variation. For fixed y_i the Gaussian law of
  # c | y_i differs from the original Gaussian population. Integrate
  # A(c | y_i)/A(c) under that conditional law.
  m <- args[[1L]]
  se <- args[[3L]][axis]
  total <- H[axis,axis] + I[axis,axis]
  y <- se * z
  base <- stats::dnorm(y, m[axis], sqrt(total)) * se
  if (all(args[[5L]] == 1) || all(diag(I)[args[[7L]] != 0] == 0)) return(base)
  sign <- args[[8L]][1L]
  cuts <- args[[4L]]
  reflected <- args[[9L]]
  rank <- 1L + vapply(seq_along(z), function(j) {
    eq <- sign * z[j] == cuts
    tie <- if (side[j] != 0L) (sign * side[j] < 0L) else (reflected != 0)
    sum(sign * z[j] < cuts | (eq & tie))
  }, 0L)
  # In product selection a zero-weight step contributes exactly zero.
  # For a best-result rule another eligible sibling can still win, but
  # only at a better rank in the same publication.
  possible <- rep(TRUE, length(z))
  if (args[[7L]][axis] != 0) {
    possible <- args[[5L]][rank] > 0
    if (args[[8L]][2L] > 0) {
      other <- which(args[[7L]] != 0 & seq_along(m) != axis)
      if (args[[8L]][2L] == 2) {
        group <- args[[8L]][7L + seq_along(m)]
        other <- other[group[other] == group[axis]]
      }
      if (length(other)) {
        best <- min(args[[6L]][args[[5L]] > 0])
        possible <- possible | args[[6L]][rank] >= best
      }
    }
  }
  if (!any(possible)) return(numeric(length(z)))
  # Fixing a row at its bin representative avoids losing a one-sided limit
  # when the outcome is mapped from z back into the original units.
  representatives <- c(cuts[1L] + 1, (cuts[-1L] + cuts[-length(cuts)]) / 2, cuts[length(cuts)] - 1)
  fixed <- sign * se * representatives[rank]
  center <- m + tcrossprod(H[,axis]/total, y-m[axis])
  residual <- H - tcrossprod(H[,axis])/total
  e <- eigen(residual, symmetric = TRUE)
  active <- e$values > max(abs(H)) * 64 * length(m) * .Machine$double.eps
  root <- sweep(e$vectors[,active,drop=FALSE], 2L, sqrt(e$values[active]), "*")
  d <- ncol(root)
  ratio <- if (I[axis,axis] > 0) I[,axis]/I[axis,axis] else numeric(length(m))
  conditional <- I - tcrossprod(ratio)*I[axis,axis]
  conditional[axis,] <- conditional[,axis] <- 0
  args[[2L]] <- as.numeric(I)
  inner <- args
  inner[[2L]] <- as.numeric(conditional)
  point <- numeric(length(m))
  integrate <- function(rule) {
    result <- numeric(length(z))
    for (q in seq_along(rule$weights)) {
      context <- center + drop(root %*% rule$nodes[,q])
      candidate <- context + tcrossprod(ratio, y-context[axis,])
      candidate[axis,] <- fixed
      if (I[axis,axis] == 0) context[axis,] <- fixed
      for (j in which(possible)) {
        args[[1L]] <- context[,j]
        inner[[1L]] <- candidate[,j]
        result[j] <- result[j] + rule$weights[q] * exp(.selection_native(point, inner) -
                                                         .selection_native(point, args))
      }
    }
    result * base
  }
  if (!d) return(integrate(.projection_rule(0L, 1L, 1L)))
  last <- NULL
  orders <- if (d == 1L) c(9L, 15L, 25L, 41L, 67L, 105L) else {
    n <- control$points_per_scramble
    while (max(n) < control$max_points_per_scramble) n <- c(n, min(2 * max(n), control$max_points_per_scramble))
    n
  }
  for (order in orders) {
    reps <- if (d == 1L) 1L else control$scrambles
    draws <- matrix(0, length(z), reps)
    for (i in seq_len(reps)) draws[,i] <- integrate(.projection_rule(d, order, control$seed + i))
    current <- rowMeans(draws)
    scale <- max(current)
    error <- if (reps == 1L) 0 else 2.36 * max(apply(draws, 1L, stats::sd)) / sqrt(reps)
    if ((!is.null(last) || length(orders) == 1L) && error <= control$relative_tolerance * scale &&
        (is.null(last) || max(abs(current-last)) <= control$relative_tolerance * scale)) return(current)
    last <- current
  }
  .unsupported("A selection projection outside the requested integration tolerance")
}

# See `.project_event()` for the model and derivation.
.project_part <- function(a, draws, i, part, loc_part, H, I, z, side, control) {
  args <- .selection_args(a, draws, i, part, loc_part, I)
  # The publication law cancels for ordinary rows and for complete
  # conditioning with positive weights. Integrate their Gaussian marginal
  # directly, preserving the unconditional variance of every coordinate.
  if (all(args[[5L]] == 1) || all(diag(I)[args[[7L]] != 0] == 0)) {
    sd <- sqrt(diag(H) + diag(I))
    out <- numeric(length(z))
    for (j in seq_along(part)) {
      se <- args[[3L]][j]
      out <- out + se * stats::dnorm(se * z, args[[1L]][j], sd[j])
    }
    return(out)
  }
  args[[8L]][3:7] <- c(control$points_per_scramble, control$max_points_per_scramble,
                       control$scrambles, control$relative_tolerance, control$seed)
  projected <- tryCatch(.Call(C_rm_projection, args, H, as.numeric(z), as.integer(side)),
    error = function(e) stop(errorCondition(conditionMessage(e),
      class = c("RoBMA_selection_integration_error", "RoBMA_numerical_unavailable"), call = NULL)))
  if (is.null(projected)) {
    projected <- numeric(length(z))
    for (j in seq_along(part)) {
      projected <- projected + .project_event(args, H, I, j, z, side, control)
    }
  }
  projected
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Selected predictive z curves at three conditioning depths
#'
#' Computes the fitted curve for `.z_slices()` in joint selection models.
#'
#' @section Model and estimand of the fitted z curve:
#' At each parameter draw the target for \eqn{k} estimates is the
#' equal-weight density of a fresh reported z score at the requested depth:
#' \deqn{f(z)=k^{-1}\sum_{i=1}^k f_{\tilde Y_i/\mathrm{se}_i}(z).}
#' Use a new population at marginal depth, the fitted shared effect and
#' fresh within-cluster variation at cluster depth, and the fitted truth
#' with its conditional uncertainty at estimate depth. Replicate with
#' the original sampling covariance \eqn{V}. Given a context with covariance
#' \eqn{H}, normalize the reporting event over integrated variation
#' \eqn{I} as in `.project_event()` before averaging contexts.
#'
#' @section Derivation:
#' 1. Multiply `BayesTools::bt_contributions()` for `a$model` and `draws`
#'    by the transposed design and apply `.bias_shift()`. At marginal
#'    depth `.selection_frame()` supplies retained random covariance for
#'    `H` and integrated covariance for `I`. Add \eqn{V} to `H` if sampling
#'    is conditioned. Otherwise `I` already includes it.
#' 2. For fitted effects with Gaussian covariance \eqn{C} and independent
#'    observation remainder \eqn{N}, let \eqn{r} be the observed residual
#'    after retained shifts. Regress the effect on their sum. The gain
#'    `K_gain` is \eqn{K=C(C+N)^{-1}}. The shift is \eqn{Kr} and
#'    subtracting the projection leaves covariance
#'    \deqn{H_*=(\mathrm{Id}-K)C(\mathrm{Id}-K)^\top+KNK^\top.}
#'    At fixed observed outcomes the publication multiplier is constant
#'    in this allocation. If \eqn{N=0} the residual identifies the effect.
#' 3. At estimate depth with integrated sampling take \eqn{C=G}, the
#'    integrated effect covariance. For unit powers \eqn{N=V}. For an
#'    independently powered row the fitted Gaussian kernel gives
#'    \eqn{N_{ii}=V_{ii}/w_i} by multiplying its quadratic by \eqn{w_i}.
#'    Replication uses \eqn{H=H_*} and \eqn{I=V}. With retained sampling the truth is
#'    \eqn{y-e}. A fresh retained error then fixes the candidate, so the
#'    positive tilt cancels and each z density has unit SD.
#' 4. At cluster depth use the fitted retained cluster shift, or apply step 2
#'    with `C_blk` the integrated cluster covariance and `N_blk` the remaining
#'    integrated variation (integrated within variance plus the sampling
#'    variance from step 3 if sampling is integrated). Both fitted
#'    updates use the original \eqn{V_{ii}} in place of \eqn{V_{ii}/w_i},
#'    ignoring nonunit powers in the gain and conditional covariance.
#'    Add fresh within and sampling variances to \eqn{H} or \eqn{I}
#'    according to each source's role.
#' 5. For product weights split by connected components of `I` because
#'    other factors cancel at each context. For best selection keep whole
#'    publications. Sum the projected rows across blocks and divide by
#'    the number of estimates, also in the batched route.
#'
#' @section What must not change:
#' Keep prediction depth separate from the selection conditioning choices.
#' Use fitted uncertainty only for retained prediction targets. Replication
#' always adds the original sampling variance.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-milestone7-zplot.R` and `tests/testthat/test-zplot.R`.
#'
#' @param a Prepared analysis.
#' @param rows Selected parameter draw indices.
#' @param z,side Grid and directions at cuts.
#' @param control Optional integration controls.
#' @param depth Marginal, cluster or estimate conditioning.
#' @return Draw by grid matrix of densities.
#' @noRd
.selection_z_density <- function(a, rows, z, side, control, depth = "marginal") {
  if (is.null(control)) control <- a$selection$control
  draws <- a$draws[rows, , drop = FALSE]
  mu <- BayesTools::bt_contributions(a$model, draws) %*% t(a$design$matrix)
  loc <- .bias_shift(a, draws, mu)
  tau <- .study_scales(a, draws)
  s <- a$selection
  if (depth == "marginal") {
    frame <- .selection_frame(a, draws, mu, tau, skip_reconstruction = TRUE)
    out <- matrix(0, length(rows), length(z))
    threads <- .selection_threads(a)
    if (threads > 1L && length(rows) > 1L) {
      tasks <- list()
      meta <- list()
      nt <- 0L
      for (i in seq_along(rows)) {
        partitions <- s$partition
        if (s$best[draws[i, "bias_indicator"]]) {
          partitions <- split(seq_along(a$y), s$publication_groups)
        } else {
          groups <- lapply(partitions, function(part) {
            I <- .covariance_slice(frame$cov, i, part)
            lapply(.dependency_blocks(I), function(index) part[index])
          })
          partitions <- do.call(c, groups)
        }
        for (part in partitions) {
          H <- .covariance_slice(frame$retained_cov, i, part)
          if (s$sampling) H <- H + s$known[part, part, drop = FALSE]
          I <- .covariance_slice(frame$cov, i, part)
          args <- .selection_args(a, draws, i, part, loc[i, part], I)
          if (all(args[[5L]] == 1) || all(diag(I)[args[[7L]] != 0] == 0)) {
            sd <- sqrt(diag(H) + diag(I))
            for (j in seq_along(part)) {
              se <- args[[3L]][j]
              out[i, ] <- out[i, ] + se * stats::dnorm(se * z, args[[1L]][j], sd[j])
            }
          } else {
            args[[8L]][3:7] <- c(control$points_per_scramble, control$max_points_per_scramble,
                                 control$scrambles, control$relative_tolerance, control$seed)
            nt <- nt + 1L
            tasks[[nt]] <- list(args, H)
            meta[[nt]] <- list(i = i, part = part, args = args, H = H, I = I)
          }
        }
      }
      if (nt > 0L) {
        proj_mat <- tryCatch(
          .Call(C_rm_projection_batch, tasks, as.numeric(z), as.integer(side), as.integer(threads)),
          error = function(e) stop(errorCondition(conditionMessage(e),
            class = c("RoBMA_selection_integration_error", "RoBMA_numerical_unavailable"), call = NULL))
        )
        for (t in seq_len(nt)) {
          m <- meta[[t]]
          col_t <- proj_mat[, t]
          if (anyNA(col_t)) {
            col_t <- numeric(length(z))
            for (j in seq_along(m$part)) {
              col_t <- col_t + .project_event(m$args, m$H, m$I, j, z, side, control)
            }
          }
          out[m$i, ] <- out[m$i, ] + col_t
        }
      }
      return(out / length(a$y))
    }
    for (i in seq_along(rows)) {
      partitions <- s$partition
      if (s$best[draws[i, "bias_indicator"]]) {
        # Integrated covariance never links distinct best-result events.
        # Conditional on retained error their normalized laws factor, so all
        # unrelated events cancel. Retain the complete marginal covariance
        # of the requested publication, including known sampling error.
        partitions <- split(seq_along(a$y), s$publication_groups)
      } else {
        # For a product event only integrated covariance connects the
        # factors inside a normalizer. Crossed retained errors can be
        # marginalized separately for each connected component.
        groups <- lapply(partitions, function(part) {
          I <- .covariance_slice(frame$cov, i, part)
          lapply(.dependency_blocks(I), function(index) part[index])
        })
        partitions <- do.call(c, groups)
      }
      for (part in partitions) {
        H <- .covariance_slice(frame$retained_cov, i, part)
        if (s$sampling) H <- H + s$known[part, part, drop = FALSE]
        I <- .covariance_slice(frame$cov, i, part)
        out[i, ] <- out[i, ] + .project_part(a, draws, i, part, loc[i, part], H, I, z, side, control)
      }
    }
    return(out / length(a$y))
  }

  frame <- .selection_frame(a, draws, mu, tau, skip_reconstruction = FALSE)
  out <- matrix(0, length(rows), length(z))
  if (depth == "estimate") {
    for (i in seq_along(rows)) {
      if (s$sampling) {
        # Conditional on realized sampling error e and retained blocks, the
        # fitted true effect is y - e deterministically. A fresh sampling-
        # conditioned replicate fixes the outcome outside positive selection,
        # so the selection factor cancels identically.
        theta <- a$y - frame$sampled_error[i, ]
        for (j in seq_along(a$y)) {
          out[i, ] <- out[i, ] + stats::dnorm(z, theta[j] / a$se[j], 1)
        }
        next
      }
      is_best <- s$best[draws[i, "bias_indicator"]]
      for (blk in s$partition) {
        m <- length(blk)
        G_blk <- .covariance_slice(frame$G, i, blk)
        V_blk <- s$known[blk, blk, drop = FALSE]
        mu_blk <- frame$mean[i, blk]
        if (any(G_blk != 0)) {
          P <- .precision(G_blk + V_blk, rows[i])
          K_gain <- G_blk %*% P
          comp <- diag(m) - K_gain
          mu_post <- as.numeric(mu_blk + K_gain %*% (a$y[blk] - mu_blk))
          H_post <- comp %*% G_blk %*% t(comp) + K_gain %*% V_blk %*% t(K_gain)
          H_post <- 0.5 * (H_post + t(H_post))
        } else {
          mu_post <- mu_blk
          H_post <- matrix(0, m, m)
        }
        I_blk <- V_blk
        subparts <- if (is_best) {
          split(seq_len(m), s$publication_groups[blk])
        } else {
          .dependency_blocks(I_blk)
        }
        for (sub in subparts) {
          part <- blk[sub]
          H <- H_post[sub, sub, drop = FALSE]
          I <- I_blk[sub, sub, drop = FALSE]
          out[i, ] <- out[i, ] + .project_part(a, draws, i, part, mu_post[sub], H, I, z, side, control)
        }
      }
    }
    return(out / length(a$y))
  }

  # depth == "cluster" (specialized clustered model with joint selection plan)
  within_mat <- .within(a, draws, tau)
  retained_cluster <- frame$retained_blocks$cluster
  for (i in seq_along(rows)) {
    is_best <- s$best[draws[i, "bias_indicator"]]
    for (blk in s$partition) {
      m <- length(blk)
      if (!is.null(retained_cluster)) {
        mu_cl <- loc[i, blk] + retained_cluster[i, blk]
        H_cl <- matrix(0, m, m)
      } else {
        C_blk <- .covariance_slice(frame$G_blocks$cluster, i, blk)
        if (!any(C_blk != 0)) {
          mu_cl <- loc[i, blk]
          H_cl <- matrix(0, m, m)
        } else {
          E_blk <- if (!is.null(frame$G_blocks$estimate)) {
            .covariance_slice(frame$G_blocks$estimate, i, blk)
          } else {
            matrix(0, m, m)
          }
          N_blk <- (if (s$sampling) matrix(0, m, m) else s$known[blk, blk, drop = FALSE]) + E_blk
          r_blk <- a$y[blk] - frame$location[i, blk]
          if (!any(N_blk != 0)) {
            mu_cl <- loc[i, blk] + r_blk
            H_cl <- matrix(0, m, m)
          } else {
            P <- .precision(C_blk + N_blk, rows[i])
            K_gain <- C_blk %*% P
            comp <- diag(m) - K_gain
            mu_cl <- as.numeric(loc[i, blk] + K_gain %*% r_blk)
            H_cl <- comp %*% C_blk %*% t(comp) + K_gain %*% N_blk %*% t(K_gain)
            H_cl <- 0.5 * (H_cl + t(H_cl))
          }
        }
      }
      W_blk <- diag(as.numeric(within_mat[i, blk]^2), nrow = m, ncol = m)
      V_blk <- s$known[blk, blk, drop = FALSE]
      H_blk <- H_cl
      I_blk <- matrix(0, m, m)
      if (s$roles[["estimate"]] == "condition") H_blk <- H_blk + W_blk else I_blk <- I_blk + W_blk
      if (s$sampling) H_blk <- H_blk + V_blk else I_blk <- I_blk + V_blk
      subparts <- if (is_best) {
        split(seq_len(m), s$publication_groups[blk])
      } else {
        .dependency_blocks(I_blk)
      }
      for (sub in subparts) {
        part <- blk[sub]
        H <- H_blk[sub, sub, drop = FALSE]
        I <- I_blk[sub, sub, drop = FALSE]
        out[i, ] <- out[i, ] + .project_part(a, draws, i, part, mu_cl[sub], H, I, z, side, control)
      }
    }
  }
  out / length(a$y)
}
