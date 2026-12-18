# A replicate is a joint Gaussian vector under the retained context,
# tilted by the publication event. The sampling SE sets the cuts, while
# the integrated covariance sets conditional variances and dependencies.
.publication_error <- function(message) {
  stop(errorCondition(message, call = NULL,
       class = c("RoBMA_publication_rng_error", "RoBMA_numerical_unavailable")))
}

.publication_intervals <- function(mu, sd, se, b, weight) {
  cuts <- (b$z * se - b$sign * mu) / sd
  n <- length(weight)
  hi <- cuts[seq_len(n)]
  lo <- cuts[1L + seq_len(n)]
  mass <- log(weight) + .log_interval_mass(lo, hi)
  if (anyNA(mass) || !any(is.finite(mass))) {
    .publication_error("No publication interval has resolvable positive probability.")
  }
  list(lo = lo, hi = hi, mass = mass, total = .log_total(mass))
}

.publication_index <- function(log_mass) {
  if (length(log_mass) == 1L) return(1L)
  sample.int(length(log_mass), 1L, prob = exp(log_mass - max(log_mass)))
}

.publication_innovation <- function(intervals, sign) {
  j <- .publication_index(intervals$mass)
  lo <- intervals$lo[j]
  hi <- intervals$hi[j]
  # Reflect the right tail before interpolation in log-CDF coordinates.
  right <- lo > 0
  left <- stats::pnorm(if (right) -hi else lo, log.p = TRUE)
  top <- stats::pnorm(if (right) -lo else hi, log.p = TRUE)
  u <- stats::runif(1L)
  z <- stats::qnorm(top + log(u + (1 - u) * exp(left - top)), log.p = TRUE)
  if (!is.finite(z)) .publication_error("A selected Normal innovation is outside numerical range.")
  sign * if (right) -z else z
}

# One eligible anchor is sampled from its selected marginal and the full
# vector is drawn conditionally on that coordinate. The Gaussian update
# also works for singular covariance and retains every exempt neighbour.
.publication_anchor <- function(mu, M, se, b, weight, eligible, ranks, budget) {
  sd <- sqrt(diag(M))
  root <- .prediction_root(M)
  eligible_rows <- which(eligible)
  b$exempt <- rep(FALSE, length(eligible_rows))
  events <- lapply(eligible_rows, function(j) {
    if (sd[j] == 0) {
      local <- b
      local$exempt <- FALSE
      bin <- .selection_regions(local, mu[j], se[j])
      return(list(total = log(weight[bin])))
    }
    .publication_intervals(mu[j], sd[j], se[j], b, weight)
  })
  log_mass <- vapply(events, function(s) s$total, 0)
  best <- !is.null(ranks)
  if (!any(is.finite(log_mass)) || (!best && any(!is.finite(log_mass)))) {
    .publication_error("A deterministic outcome rules out the publication event.")
  }
  for (attempt in seq_len(budget)) {
    # Under best the proposal density is proportional to the Gaussian
    # times the sum of the eligible weights. Its normalizer is the sum
    # of their marginal normalizers. This avoids rejecting rare reports
    # before even one member has reached a positively weighted interval.
    index <- if (best) .publication_index(log_mass) else which.min(log_mass)
    j <- eligible_rows[index]
    noise <- drop(stats::rnorm(nrow(root)) %*% root)
    if (sd[j] > 0) {
      target <- sd[j] * .publication_innovation(events[[index]], b$sign)
      noise <- noise + M[, j] / M[j, j] * (target - noise[j])
      noise[j] <- target
    }
    y <- mu + noise
    bin <- .selection_regions(b, y[eligible], se[eligible])
    scores <- log(weight[bin])
    if (!is.finite(scores[index])) .publication_error("A selected outcome rounded across its cutoff.")
    accept <- if (best) {
      scores[which.min(ranks[bin])] - .log_total(scores)
    } else {
      # The anchor contributes its own selected marginal. Every remaining
      # factor is bounded by the maximum weight, normalized to one.
      sum(scores[-index])
    }
    if (log(stats::runif(1L)) < accept) return(y)
  }
  .publication_error("Joint publication sampling exhausted its proposal budget. Increase max_points_per_scramble or check the publication event.")
}

# Identify D + u u' only when every off-diagonal entry agrees. A dense
# residual is never discarded. Solving on the correlation scale avoids
# using the units of any one outcome as a tolerance.
.publication_factor <- function(M) {
  k <- nrow(M)
  if (k < 3L || any(diag(M) <= 0)) return(NULL)
  sd <- sqrt(diag(M))
  C <- M / tcrossprod(sd)
  diag(C) <- 0
  pivot <- which.max(abs(C))
  if (!length(pivot) || C[pivot] == 0) return(NULL)
  i <- 1L + (pivot - 1L) %% k
  j <- 1L + (pivot - 1L) %/% k
  h <- which.max(pmin(abs(C[i, ]), abs(C[j, ])))
  if (C[j, h] == 0) return(NULL)
  v <- C[i, j] * (C[i, h] / C[j, h])
  tol <- 64 * .Machine$double.eps
  if (!is.finite(v) || v <= 0 || v >= 1 - tol) return(NULL)
  u <- C[i, ] / sqrt(v)
  u[i] <- sqrt(v)
  if (any(!is.finite(u)) || any(abs(u) >= 1 - tol)) return(NULL)
  actual <- tcrossprod(u)
  diag(actual) <- 0
  if (any(abs(actual - C) > tol * pmax(1, abs(C)))) return(NULL)
  list(loading = u * sd, residual = sd * sqrt(1 - u^2))
}

# Identify an exact two-level nested covariance on unit = se or unit = 1:
# M_ij = u_i u_j (common + extra_g * I(g_i == g_j) + v_i * I(i == j))
# with common >= 0, extra_g >= 0, v_i > 0, and 1 < G < k groups.
.publication_nested <- function(M, se) {
  k <- nrow(M)
  if (k < 3L || any(diag(M) <= 0)) return(NULL)
  detect <- function(unit) {
    if (any(!is.finite(unit) | unit <= 0)) return(NULL)
    C <- M / tcrossprod(unit)
    if (any(!is.finite(C))) return(NULL)
    off <- C[row(C) != col(C)]
    common <- min(off)
    if (!is.finite(common) || common < 0) return(NULL)
    eps <- 64 * .Machine$double.eps
    close <- function(a, b) abs(a - b) <= eps * pmax(abs(a), abs(b))
    groups <- list()
    owner <- integer(k)
    extra <- numeric(0)
    for (i in seq_len(k)) {
      if (owner[i] > 0L) next
      id <- length(groups) + 1L
      members <- i
      owner[i] <- id
      level <- common
      if (i < k) {
        for (j in seq.int(i + 1L, k)) {
          if (!close(C[i, j], common)) {
            if (owner[j] > 0L) return(NULL)
            level <- C[i, j]
            members <- c(members, j)
            owner[j] <- id
          }
        }
      }
      if (!(level >= common)) return(NULL)
      groups[[id]] <- members
      extra[id] <- level - common
    }
    G <- length(groups)
    if (G <= 1L || G >= k) return(NULL)
    pred <- matrix(common, k, k) + outer(owner, owner, "==") * extra[owner]
    off_mask <- row(C) != col(C)
    if (any(abs(pred[off_mask] - C[off_mask]) > eps * pmax(abs(pred[off_mask]), abs(C[off_mask])))) return(NULL)
    v <- diag(C) - common - extra[owner]
    if (any(!is.finite(v) | v <= 0)) return(NULL)
    list(unit = unit, common = common, parent = sqrt(common),
         extra = sqrt(extra), groups = groups, owner = owner, sd = sqrt(v))
  }
  plan <- detect(se)
  if (!is.null(plan)) return(plan)
  detect(rep(1, k))
}

# Exact upper bound on sum_i log P_i(Y_i) when mean_i lies in [small_i, large_i].
# small and large are E x C matrices (E eligible items, C cells).
.box_envelope <- function(small, large, residual, se, cuts, weight) {
  baseline <- min(weight)
  E <- nrow(small)
  C <- ncol(small)
  top <- matrix(log(baseline), E, C)
  for (j in which(weight > baseline)) {
    lo <- se * cuts[j + 1L]
    hi <- se * cuts[j]
    midpoint <- (lo + hi) / 2
    mode <- pmin(large, pmax(small, midpoint))
    unbounded <- !is.finite(mode)
    mode[unbounded] <- 0
    value <- .log_interval_mass((lo - mode) / residual, (hi - mode) / residual)
    value[unbounded] <- 0
    dim(value) <- c(E, C)
    value <- value + log(weight[j] - baseline)
    peak <- pmax(top, value)
    present <- is.finite(peak)
    top[present] <- peak[present] + log(exp(top[present] - peak[present]) +
                                           exp(value[present] - peak[present]))
  }
  colSums(pmin(top, 0))
}

# Exact zero-quadrature hierarchical rejection sampler for two-level nested
# covariances: Y_i = mu_i + u_i * (parent * Z_0 + extra_g * Z_g + sd_i * eps_i).
# Proposes Z_0 from a piecewise-constant envelope over M_cell >= h_direct * prod_g tilde_P_g,
# then Z_g | Z_0 independently from each group's exact piecewise-constant proposal
# (normalizer tilde_P_g), and accepts with the exact ratio so all quadrature error is zero.
.publication_tilt_nested <- function(mu, plan, se, b, weight, eligible, budget) {
  G <- length(plan$groups)
  if (plan$common == 0 || !any(eligible)) {
    z0 <- if (plan$common == 0) 0 else stats::rnorm(1L)
    out <- numeric(length(mu))
    for (g in seq_len(G)) {
      idx <- plan$groups[[g]]
      mu_g <- mu[idx] + plan$unit[idx] * (plan$parent * z0)
      el_g <- eligible[idx]
      sd_g <- plan$unit[idx] * plan$sd[idx]
      if (plan$extra[g] > 0) {
        ld_g <- plan$unit[idx] * plan$extra[g]
        out[idx] <- if (any(el_g)) {
          .publication_tilt(mu_g, list(loading = ld_g, residual = sd_g), se[idx], b, weight, el_g, budget)
        } else {
          mu_g + ld_g * stats::rnorm(1L) + sd_g * stats::rnorm(length(idx))
        }
      } else {
        innov <- numeric(length(idx))
        for (j in which(el_g)) {
          innov[j] <- .publication_innovation(.publication_intervals(mu_g[j], sd_g[j], se[idx[j]], b, weight), b$sign)
        }
        if (any(!el_g)) innov[!el_g] <- stats::rnorm(sum(!el_g))
        out[idx] <- mu_g + sd_g * innov
      }
    }
    return(out)
  }

  # Split groups into direct (extra == 0 or <= 1 eligible item; integrate Z_g analytically)
  # and nested (extra > 0 with >= 2 eligible items; sample Z_g jointly with Z_0).
  direct_idx <- integer(0)
  direct_sd <- numeric(0)
  nested_g <- integer(0)
  for (g in seq_len(G)) {
    idx <- plan$groups[[g]]
    el <- idx[eligible[idx]]
    if (!length(el)) next
    if (plan$extra[g] == 0 || length(el) == 1L) {
      direct_idx <- c(direct_idx, el)
      direct_sd <- c(direct_sd, plan$unit[el] * sqrt(plan$extra[g]^2 + plan$sd[el]^2))
    } else {
      nested_g <- c(nested_g, g)
    }
  }

  if (!length(nested_g) && !length(direct_idx)) {
    # All outcomes are exempt from selection: sample directly from the nested Gaussian.
    z0 <- stats::rnorm(1L)
    out <- numeric(k)
    for (g in seq_len(G)) {
      idx <- plan$groups[[g]]
      z_g <- if (plan$extra[g] > 0) stats::rnorm(1L) else 0
      out[idx] <- mu[idx] + plan$unit[idx] * (plan$parent * z0 + plan$extra[g] * z_g + plan$sd[idx] * stats::rnorm(length(idx)))
    }
    return(out)
  }

  has_shared_extra <- any(vapply(seq_len(G), function(g) {
    plan$extra[g] > 0 && length(plan$groups[[g]]) > 1L
  }, logical(1)))
  if (!length(nested_g) && !has_shared_extra) {
    # All active groups collapsed to a 1-factor model in Z_0 with no shared group
    # variance among multi-item groups (no exempt siblings sharing extra[g]).
    ld0 <- plan$unit * plan$parent
    sd_eff <- plan$unit * sqrt(plan$extra[plan$owner]^2 + plan$sd^2)
    return(.publication_tilt(mu, list(loading = ld0, residual = sd_eff), se, b, weight, eligible, budget))
  }

  K <- length(nested_g)
  g_el <- lapply(nested_g, function(g) {
    idx <- plan$groups[[g]]
    idx[eligible[idx]]
  })
  g_center <- lapply(g_el, function(el) b$sign * mu[el])
  g_ld0 <- lapply(g_el, function(el) b$sign * plan$unit[el] * plan$parent)
  g_ld1 <- lapply(seq_len(K), function(k) b$sign * plan$unit[g_el[[k]]] * plan$extra[nested_g[k]])
  g_sd <- lapply(g_el, function(el) plan$unit[el] * plan$sd[el])
  g_se <- lapply(g_el, function(el) se[el])

  # Group grids on Z_g (6 initial cells each; refined only when a group gap rejects).
  init_cuts <- c(-2.5, -1, 0, 1, 2.5)
  gl <- replicate(K, c(-Inf, init_cuts), simplify = FALSE)
  gr <- replicate(K, c(init_cuts, Inf), simplify = FALSE)
  gm <- lapply(seq_len(K), function(k) .log_interval_mass(gl[[k]], gr[[k]]))

  mono_dec <- all(diff(weight) <= 0)
  mono_inc <- all(diff(weight) >= 0)
  monotone <- mono_dec || mono_inc
  inc_in_z <- (mono_dec && b$sign > 0) || (mono_inc && b$sign < 0)

  # Exact log h_k(z0, z1_vec) for a vector of z1 points (handles +/-Inf cleanly).
  eval_point_logh <- function(k, z0, z1_vec) {
    center <- g_center[[k]] + g_ld0[[k]] * z0
    ld1 <- g_ld1[[k]]
    sd_k <- g_sd[[k]]
    se_k <- g_se[[k]]
    # For a single point z1, small == large == center + ld1 * z1.
    pt <- center + outer(ld1, z1_vec)
    .box_envelope(pt, pt, sd_k, se_k, b$z, weight)
  }

  # Upper bound U_{k, c}(z0) over each cell [gl[[k]][c], gr[[k]][c]] at scalar z0.
  group_bounds_at <- function(k, z0) {
    if (monotone) {
      end_pt <- if (inc_in_z) gr[[k]] else gl[[k]]
      out <- numeric(length(end_pt))
      fin <- is.finite(end_pt)
      if (any(fin)) out[fin] <- eval_point_logh(k, z0, end_pt[fin])
      return(out)
    }
    .factor_envelope(gl[[k]], gr[[k]], g_center[[k]] + g_ld0[[k]] * z0,
                     g_ld1[[k]], g_sd[[k]], g_se[[k]], b$z, weight)
  }

  # Upper bound M_cell >= h_direct(z0) * prod_k tilde_P_k(z0) over z0 in [L, R].
  z0_envelope <- function(left, right) {
    n_cells <- length(left)
    out <- numeric(n_cells)
    if (length(direct_idx)) {
      out <- out + .factor_envelope(
        left, right, b$sign * mu[direct_idx],
        b$sign * plan$unit[direct_idx] * plan$parent,
        direct_sd, se[direct_idx], b$z, weight
      )
    }
    if (monotone) {
      pt <- if (inc_in_z) right else left
      fin_idx <- which(is.finite(pt))
      if (length(fin_idx)) {
        for (k in seq_len(K)) {
          end_g <- if (inc_in_z) gr[[k]] else gl[[k]]
          fin_g <- which(is.finite(end_g))
          cg <- length(end_g)
          # Evaluate all (fin_idx x fin_g) pairs in one vectorized .box_envelope call.
          if (length(fin_g)) {
            z0_rep <- rep(pt[fin_idx], each = length(fin_g))
            z1_rep <- rep(end_g[fin_g], times = length(fin_idx))
            pts <- g_center[[k]] + outer(g_ld0[[k]], z0_rep) + outer(g_ld1[[k]], z1_rep)
            vals <- .box_envelope(pts, pts, g_sd[[k]], g_se[[k]], b$z, weight)
          }
          u_mat <- matrix(0, cg, length(fin_idx))
          if (length(fin_g)) u_mat[fin_g, ] <- vals
          a_mat <- u_mat + gm[[k]]
          top <- apply(a_mat, 2L, max)
          fin_c <- is.finite(top)
          lp <- rep(-Inf, length(fin_idx))
          if (any(fin_c)) {
            lp[fin_c] <- top[fin_c] + log(colSums(exp(sweep(a_mat[, fin_c, drop = FALSE], 2L, top[fin_c], "-"))))
          }
          out[fin_idx] <- out[fin_idx] + pmin(0, lp)
        }
      }
      return(pmin(0, out))
    }
    # Non-monotone weights: exact 2D rectangle bound over [left, right] x [gl, gr].
    for (ci in seq_len(n_cells)) {
      L0 <- left[ci]
      R0 <- right[ci]
      for (k in seq_len(K)) {
        a0 <- g_ld0[[k]] * L0
        b0 <- g_ld0[[k]] * R0
        s0 <- pmin(a0, b0)
        l0 <- pmax(a0, b0)
        a1 <- outer(g_ld1[[k]], gl[[k]])
        b1 <- outer(g_ld1[[k]], gr[[k]])
        small <- g_center[[k]] + s0 + pmin(a1, b1)
        large <- g_center[[k]] + l0 + pmax(a1, b1)
        u_vec <- .box_envelope(small, large, g_sd[[k]], g_se[[k]], b$z, weight)
        out[ci] <- out[ci] + pmin(0, .log_total(gm[[k]] + u_vec))
      }
    }
    pmin(0, out)
  }

  left <- c(-Inf, init_cuts)
  right <- c(init_cuts, Inf)
  bound <- z0_envelope(left, right)
  area <- .log_interval_mass(left, right) + bound
  accepted <- FALSE
  z0 <- 0
  zg <- numeric(K)
  ev_direct <- NULL
  ev_nested <- vector("list", K)
  n_b <- length(weight)
  log_w <- log(weight)
  g_ld0_p <- lapply(g_el, function(el) plan$unit[el] * plan$parent)
  g_ld1_p <- lapply(seq_len(K), function(k) plan$unit[g_el[[k]]] * plan$extra[nested_g[k]])
  g_mu <- lapply(g_el, function(el) mu[el])
  g_bse <- lapply(g_se, function(s) outer(b$z, s))

  for (attempt in seq_len(budget)) {
    if (!any(is.finite(area))) .publication_error("No resolvable probability for the nested publication factor.")
    cell <- .publication_index(area)
    z0 <- .publication_innovation(list(lo = left[cell], hi = right[cell], mass = 0), 1)
    u_acc <- log(stats::runif(1L))

    # Direct groups contribution at z0.
    log_direct <- 0
    if (length(direct_idx)) {
      ev_direct <- lapply(seq_along(direct_idx), function(m) {
        j <- direct_idx[m]
        .publication_intervals(mu[j] + plan$unit[j] * plan$parent * z0, direct_sd[m], se[j], b, weight)
      })
      log_direct <- sum(vapply(ev_direct, `[[`, 0, "total"))
    }

    # Nested groups proposal normalizing constants tilde_P_k(z0).
    u_list <- vector("list", K)
    a_list <- vector("list", K)
    log_tp <- numeric(K)
    for (k in seq_len(K)) {
      uk <- group_bounds_at(k, z0)
      ak <- gm[[k]] + uk
      u_list[[k]] <- uk
      a_list[[k]] <- ak
      log_tp[k] <- .log_total(ak)
    }
    log_z0_ratio <- log_direct + sum(log_tp) - bound[cell]
    if (log_z0_ratio > 1e-10) .publication_error("The nested publication factor envelope is unresolved.")

    # Early reject if the Z_0 step alone already fails u_acc.
    if (u_acc >= log_z0_ratio) {
      indices <- c(cell, length(left) + 1L)
      right[indices] <- c(z0, right[cell])
      left[indices] <- c(left[cell], z0)
      bound[indices] <- z0_envelope(left[indices], right[indices])
      area[indices] <- .log_interval_mass(left[indices], right[indices]) + bound[indices]
      next
    }

    # Draw Z_k | Z_0 independently for each nested group and check joint ratio.
    g_cells <- integer(K)
    g_gaps <- numeric(K)
    log_g_ratio <- 0
    for (k in seq_len(K)) {
      ck <- .publication_index(a_list[[k]])
      g_cells[k] <- ck
      zk <- .publication_innovation(list(lo = gl[[k]][ck], hi = gr[[k]][ck], mass = 0), 1)
      zg[k] <- zk
      m_vec <- g_mu[[k]] + g_ld0_p[[k]] * z0 + g_ld1_p[[k]] * zk
      sd_k <- g_sd[[k]]
      cuts_m <- sweep(g_bse[[k]] - rep(b$sign * m_vec, each = n_b + 1L), 2L, sd_k, "/")
      hi_m <- cuts_m[seq_len(n_b), , drop = FALSE]
      lo_m <- cuts_m[1L + seq_len(n_b), , drop = FALSE]
      mass_m <- log_w + .log_interval_mass(as.numeric(lo_m), as.numeric(hi_m))
      dim(mass_m) <- c(n_b, length(m_vec))
      top_m <- apply(mass_m, 2L, max)
      if (anyNA(mass_m) || any(!is.finite(top_m))) {
        .publication_error("No publication interval has resolvable positive probability.")
      }
      tot_m <- top_m + log(colSums(exp(sweep(mass_m, 2L, top_m, "-"))))
      ev_nested[[k]] <- list(lo = lo_m, hi = hi_m, mass = mass_m)
      lh_k <- sum(tot_m)
      gap_k <- lh_k - u_list[[k]][ck]
      if (gap_k > 1e-10) .publication_error("The nested group publication envelope is unresolved.")
      g_gaps[k] <- gap_k
      log_g_ratio <- log_g_ratio + gap_k
    }

    if (u_acc < log_z0_ratio + log_g_ratio) {
      accepted <- TRUE
      break
    }

    # Refine whichever axis had the largest envelope gap. Refining a group grid
    # only lowers tilde_P_k(z0), keeping every existing Z_0 cell bound valid.
    worst_g <- which.min(g_gaps)
    if (log_z0_ratio <= g_gaps[worst_g]) {
      indices <- c(cell, length(left) + 1L)
      right[indices] <- c(z0, right[cell])
      left[indices] <- c(left[cell], z0)
      bound[indices] <- z0_envelope(left[indices], right[indices])
      area[indices] <- .log_interval_mass(left[indices], right[indices]) + bound[indices]
    } else {
      ck <- g_cells[worst_g]
      zk <- zg[worst_g]
      idx_g <- c(ck, length(gl[[worst_g]]) + 1L)
      gr[[worst_g]][idx_g] <- c(zk, gr[[worst_g]][ck])
      gl[[worst_g]][idx_g] <- c(gl[[worst_g]][ck], zk)
      gm[[worst_g]][idx_g] <- .log_interval_mass(gl[[worst_g]][idx_g], gr[[worst_g]][idx_g])
    }
  }
  if (!accepted) .publication_error("Nested publication sampling exhausted its proposal budget.")

  # Sample all coordinates conditionally on accepted (z0, zg).
  out <- numeric(length(mu))
  for (g in seq_len(G)) {
    idx <- plan$groups[[g]]
    mu_g <- mu[idx] + plan$unit[idx] * (plan$parent * z0)
    k_pos <- match(g, nested_g)
    if (!is.na(k_pos)) {
      el_mask <- eligible[idx]
      sd_g <- plan$unit[idx] * plan$sd[idx]
      ld1_g <- plan$unit[idx] * plan$extra[g]
      innov <- numeric(length(idx))
      ev_k <- ev_nested[[k_pos]]
      n_el <- ncol(ev_k$mass)
      innov_el <- numeric(n_el)
      for (m in seq_len(n_el)) {
        innov_el[m] <- .publication_innovation(
          list(lo = ev_k$lo[, m], hi = ev_k$hi[, m], mass = ev_k$mass[, m]), b$sign
        )
      }
      innov[el_mask] <- innov_el
      if (any(!el_mask)) innov[!el_mask] <- stats::rnorm(sum(!el_mask))
      out[idx] <- mu_g + ld1_g * zg[k_pos] + sd_g * innov
    } else {
      el_mask <- eligible[idx]
      sd_g <- plan$unit[idx] * plan$sd[idx]
      if (!any(el_mask)) {
        out[idx] <- mu_g + plan$unit[idx] * (plan$extra[g] * stats::rnorm(1L) + plan$sd[idx] * stats::rnorm(length(idx)))
      } else if (plan$extra[g] == 0) {
        innov <- numeric(length(idx))
        for (m in which(el_mask)) {
          d_pos <- match(idx[m], direct_idx)
          innov[m] <- .publication_innovation(ev_direct[[d_pos]], b$sign)
        }
        if (any(!el_mask)) innov[!el_mask] <- stats::rnorm(sum(!el_mask))
        out[idx] <- mu_g + sd_g * innov
      } else {
        # Exactly 1 eligible item in group g with extra[g] > 0:
        # sample the eligible coordinate directly from its exact marginal given z0,
        # then sample Z_g | (Y_el, z0) from its exact conditional Gaussian!
        m_el <- which(el_mask)
        d_pos <- match(idx[m_el], direct_idx)
        y_el <- mu_g[m_el] + direct_sd[d_pos] * .publication_innovation(ev_direct[[d_pos]], b$sign)
        out[idx[m_el]] <- y_el
        if (length(idx) > 1L) {
          e2 <- plan$extra[g]^2
          v_el <- plan$sd[idx[m_el]]^2
          post_var <- v_el / (e2 + v_el)
          post_mean <- (plan$extra[g] / (e2 + v_el)) * ((y_el - mu_g[m_el]) / plan$unit[idx[m_el]])
          z_g_cond <- stats::rnorm(1L, post_mean, sqrt(post_var))
          other <- !el_mask
          out[idx[other]] <- mu_g[other] + plan$unit[idx[other]] *
            (plan$extra[g] * z_g_cond + plan$sd[idx[other]] * stats::rnorm(sum(other)))
        }
      }
    }
  }
  out
}

# The selected common factor has density proportional to phi(z) times
# the product of selection normalizers at z. Over a stratum each Gaussian
# bin probability is largest at the attainable mean nearest its midpoint.
# Summing these individual upper bounds provides an envelope for any
# nonnegative step weights, including non-monotone and two-sided rules.
.factor_envelope <- function(left, right, center, loading, residual, se, cuts, weight) {
  start <- center + outer(loading, left)
  end <- center + outer(loading, right)
  small <- pmin(start, end)
  large <- pmax(start, end)
  baseline <- min(weight)
  top <- matrix(log(baseline), length(center), length(left))
  for (j in which(weight > baseline)) {
    lo <- se * cuts[j + 1L]
    hi <- se * cuts[j]
    midpoint <- (lo + hi) / 2
    mode <- pmin(large, pmax(small, midpoint))
    unbounded <- !is.finite(mode)
    mode[unbounded] <- 0
    value <- .log_interval_mass((lo - mode) / residual, (hi - mode) / residual)
    value[unbounded] <- 0
    dim(value) <- dim(top)
    value <- value + log(weight[j] - baseline)
    peak <- pmax(top, value)
    present <- is.finite(peak)
    top[present] <- peak[present] + log(exp(top[present] - peak[present]) +
                                           exp(value[present] - peak[present]))
  }
  # The weights have already been divided by their largest value.
  colSums(pmin(top, 0))
}

.publication_tilt <- function(mu, plan, se, b, weight, eligible, budget) {
  loading <- plan$loading
  sd <- plan$residual
  varying <- which(eligible & loading != 0)
  event <- function(z, j) .publication_intervals(mu[j] + z * loading[j], sd[j], se[j], b, weight)
  if (!length(varying)) {
    z <- stats::rnorm(1L)
  } else {
    envelope <- function(left, right) {
      .factor_envelope(left, right, b$sign * mu[varying], b$sign * loading[varying],
                       sd[varying], se[varying], b$z, weight)
    }
    # The two unbounded outer strata are part of the proposal. Refine
    # only a rejected stratum, preserving the target at every attempt.
    left <- c(-Inf, -6:6)
    right <- c(-6:6, Inf)
    bound <- envelope(left, right)
    area <- .log_interval_mass(left, right) + bound
    accepted <- FALSE
    for (attempt in seq_len(budget)) {
      if (!any(is.finite(area))) .publication_error("No resolvable probability for the common publication factor.")
      cell <- .publication_index(area)
      interval <- list(lo = left[cell], hi = right[cell], mass = 0)
      z <- .publication_innovation(interval, 1)
      events <- lapply(varying, function(j) event(z, j))
      density <- sum(vapply(events, function(s) s$total, 0))
      if (density > bound[cell] + 1e-10) .publication_error("The publication factor envelope is unresolved.")
      if (log(stats::runif(1L)) < density - bound[cell]) {
        accepted <- TRUE
        break
      }
      indices <- c(cell, length(left) + 1L)
      right[indices] <- c(z, right[cell])
      left[indices] <- c(left[cell], z)
      bound[indices] <- envelope(left[indices], right[indices])
      area[indices] <- .log_interval_mass(left[indices], right[indices]) + bound[indices]
    }
    if (!accepted) .publication_error("Selected common-factor sampling exhausted its proposal budget.")
  }
  innovation <- numeric(length(mu))
  if (length(varying)) {
    innovation[varying] <- vapply(events, .publication_innovation, 0, sign = b$sign)
  }
  for (j in which(eligible & loading == 0)) {
    innovation[j] <- .publication_innovation(event(z, j), b$sign)
  }
  innovation[!eligible] <- stats::rnorm(sum(!eligible))
  mu + loading * z + sd * innovation
}

# For a nonsingular product block, sample successive selected conditional
# innovations. The omitted conditional normalizers depend on the earlier
# draws and must enter the rejection correction. Constant normalizers cancel.
.publication_product <- function(mu, M, se, b, weight, eligible, budget) {
  # A deterministic coordinate contributes a constant to the product.
  # Keep the support check, then cancel its positive weight before
  # constructing a proposal for the remaining Gaussian coordinates.
  fixed <- diag(M) == 0
  if (any(fixed)) {
    if (any(M[fixed, , drop = FALSE] != 0)) .publication_error("A fixed outcome has nonzero covariance.")
    check <- fixed & eligible
    if (any(check) && any(weight == 0)) {
      local <- b
      local$exempt <- rep(FALSE, sum(check))
      bin <- .selection_regions(local, mu[check], se[check])
      if (any(weight[bin] == 0)) .publication_error("A deterministic outcome rules out the publication event.")
    }
    keep <- !fixed
    if (!any(keep)) return(mu)
    V <- M[keep, keep, drop = FALSE]
    mu[keep] <- if (any(eligible[keep])) {
      .publication_product(mu[keep], V, se[keep], b, weight, eligible[keep], budget)
    } else mu[keep] + .gaussian_sample(V)
    return(mu)
  }
  factor <- .publication_factor(M)
  if (!is.null(factor)) return(.publication_tilt(mu, factor, se, b, weight, eligible, budget))
  nested <- .publication_nested(M, se)
  if (!is.null(nested)) return(.publication_tilt_nested(mu, nested, se, b, weight, eligible, budget))
  order <- c(which(eligible), which(!eligible))
  reordered <- M[order, order, drop = FALSE]
  L <- tryCatch(t(chol(reordered)), error = function(e) NULL)
  if (is.null(L)) return(.publication_anchor(mu, M, se, b, weight, eligible, NULL, budget))
  dependent <- rowSums(lower.tri(reordered) & reordered != 0) > 0
  for (attempt in seq_len(budget)) {
    innovation <- numeric(length(mu))
    accepted <- TRUE
    for (i in seq_len(sum(eligible))) {
      j <- order[i]
      center <- mu[j] + sum(L[i, ] * innovation)
      law <- .publication_intervals(center, L[i, i], se[j], b, weight)
      if (dependent[i] && log(stats::runif(1L)) > law$total) {
        accepted <- FALSE
        break
      }
      innovation[i] <- .publication_innovation(law, b$sign)
    }
    if (accepted) {
      innovation[!eligible[order]] <- stats::rnorm(sum(!eligible))
      y <- mu
      y[order] <- y[order] + drop(L %*% innovation)
      return(y)
    }
  }
  .publication_error("Conditional publication sampling exhausted its proposal budget. Increase max_points_per_scramble or check the publication event.")
}

.selected_joint_rng <- function(a, location, covariance, draws) {
  plan <- a$selection
  b <- a$bias
  n <- nrow(location)
  k <- ncol(location)
  if (!is.matrix(location) || any(!is.finite(location)) || !is.matrix(draws) ||
      nrow(draws) != n || length(covariance) != n || length(b$exempt) != k ||
      anyNA(b$exempt) || length(a$se) != k || any(!is.finite(a$se) | a$se <= 0)) {
    .invalid("Align selection contexts, covariance, draws and sampling errors before replication.")
  }
  parts <- plan$partition
  rows <- unlist(parts, use.names = FALSE)
  if (!setequal(rows, seq_len(k)) || anyDuplicated(rows)) .invalid("Invalid selection partition.")
  block <- integer(k)
  block[rows] <- rep(seq_along(parts), lengths(parts))
  cross <- outer(block, block, "!=")
  budget <- plan$control$max_points_per_scramble * as.double(plan$control$scrambles)
  if (length(budget) != 1L || !is.finite(budget) || budget < 1) .invalid("Missing publication sampling budget.")
  omega <- sprintf("omega[%d]", seq_len(length(b$z) - 1L))
  output <- location
  ids_all <- draws[, "bias_indicator"]
  is_sel_draw <- b$kind[ids_all] == "selection" & !all(b$exempt)
  w_norm <- matrix(NA_real_, n, length(omega))
  sel_prod_rows <- integer(0)
  is_sc <- inherits(covariance, "selection_covariances")
  if (is_sc) {
    # Validate compact selection_covariances once instead of materializing n full K x K matrices.
    sc_cov <- covariance
    if (!is.matrix(sc_cov$fixed) || !identical(dim(sc_cov$fixed), c(k, k)) ||
        any(!is.finite(sc_cov$fixed)) || !isSymmetric(unname(sc_cov$fixed)) ||
        !is.matrix(sc_cov$weights) || nrow(sc_cov$weights) != n || any(!is.finite(sc_cov$weights))) {
      .invalid("Invalid integrated covariance.")
    }
    for (km in sc_cov$kernels) {
      if (!is.matrix(km) || !identical(dim(km), c(k, k)) || any(!is.finite(km)) || !isSymmetric(unname(km))) {
        .invalid("Invalid integrated covariance.")
      }
    }
    for (rm in sc_cov$roots) {
      if (!is.matrix(rm) || !identical(dim(rm), c(n, k)) || any(!is.finite(rm))) {
        .invalid("Invalid integrated covariance.")
      }
    }
    # Ensure double/integer storage modes for the C++ fast path.
    if (!is.double(sc_cov$fixed)) storage.mode(sc_cov$fixed) <- "double"
    if (!is.double(sc_cov$weights)) storage.mode(sc_cov$weights) <- "double"
    sc_cov$kernels <- lapply(sc_cov$kernels, function(km) { if (!is.double(km)) storage.mode(km) <- "double"; km })
    sc_cov$roots <- lapply(sc_cov$roots, function(rm) { if (!is.double(rm)) storage.mode(rm) <- "double"; rm })
    sc_cov$index <- as.integer(sc_cov$index)
    sc_cross_any <- any(sc_cov$fixed[cross] != 0) || any(vapply(sc_cov$kernels, function(km) any(km[cross] != 0), logical(1L)))
  } else {
    sc_cov <- covariance
    sc_cross_any <- FALSE
  }
  for (i in seq_len(n)) {
    if (!is_sc) {
      M <- covariance[[i]]
      if (!is.matrix(M) || !identical(dim(M), c(k, k)) || any(!is.finite(M)) ||
          any(diag(M) < 0) || !isSymmetric(unname(M))) .invalid("Invalid integrated covariance.")
    }
    if (!is_sel_draw[i]) {
      M <- if (is_sc) covariance[[i]] else M
      if (is_sc && any(diag(M) < 0)) .invalid("Invalid integrated covariance.")
      output[i, ] <- location[i, ] + .gaussian_sample(M)
      next
    }
    weights <- draws[i, omega]
    if (any(!is.finite(weights) | weights < 0) || !any(weights > 0)) {
      .publication_error("At least one publication bin needs a finite positive weight.")
    }
    weights <- weights / max(weights)
    w_norm[i, ] <- weights
    id <- ids_all[i]
    best <- plan$best[id]
    if (best) {
      M <- if (is_sc) covariance[[i]] else M
      if (is_sc && any(diag(M) < 0)) .invalid("Invalid integrated covariance.")
      if (length(plan$publication_groups) != k || anyNA(plan$publication_groups) ||
          any(M[outer(plan$publication_groups, plan$publication_groups, "!=")] != 0)) {
        .invalid("Every integrated dependency must be within one publication group.")
      }
      sets <- split(seq_len(k), plan$publication_groups)
      for (indices in sets) {
        mean <- location[i, indices]
        V <- M[indices, indices, drop = FALSE]
        se <- a$se[indices]
        active <- !b$exempt[indices]
        output[i, indices] <- if (all(V == 0) && all(weights > 0)) {
          mean
        } else if (!any(active) || all(weights == 1)) {
          mean + .gaussian_sample(V)
        } else {
          .publication_anchor(mean, V, se, b, weights, active, plan$ranks[id, ], budget)
        }
      }
    } else {
      if (is_sc) {
        if (sc_cross_any && any(covariance[[i]][cross] != 0)) {
          .invalid("An integrated dependency crosses the selection partition.")
        }
      } else if (any(M[cross] != 0)) {
        .invalid("An integrated dependency crosses the selection partition.")
      }
      if (all(weights == 1)) {
        M <- if (is_sc) covariance[[i]] else M
        if (is_sc && any(diag(M) < 0)) .invalid("Invalid integrated covariance.")
        output[i, ] <- location[i, ] + .gaussian_sample(M)
      } else {
        sel_prod_rows <- c(sel_prod_rows, i)
      }
    }
  }
  if (length(sel_prod_rows)) {
    storage.mode(w_norm) <- "double"
    z_cuts_d <- as.double(b$z)
    sign_d <- as.double(b$sign)
    budget_d <- as.double(budget)
    for (indices in parts) {
      active <- !b$exempt[indices]
      if (!any(active)) {
        for (i in sel_prod_rows) {
          V <- .covariance_slice(covariance, i, indices)
          if (any(diag(V) < 0)) .invalid("Invalid integrated covariance.")
          output[i, indices] <- location[i, indices] + .gaussian_sample(V)
        }
        next
      }
      mu_blk <- location[sel_prod_rows, indices, drop = FALSE]
      storage.mode(mu_blk) <- "double"
      w_blk <- w_norm[sel_prod_rows, , drop = FALSE]
      fast <- .Call(
        C_rm_selected_joint_rng_block,
        mu_blk, sc_cov, as.integer(sel_prod_rows), as.integer(indices),
        as.double(a$se[indices]), z_cuts_d, sign_d, w_blk, as.logical(active), budget_d
      )
      ok_f <- fast$handled
      if (any(ok_f)) {
        output[sel_prod_rows[ok_f], indices] <- fast$out[ok_f, , drop = FALSE]
      }
      if (any(!ok_f)) {
        for (pos in which(!ok_f)) {
          i <- sel_prod_rows[pos]
          V <- .covariance_slice(covariance, i, indices)
          if (any(diag(V) < 0)) .invalid("Invalid integrated covariance.")
          mean <- location[i, indices]
          weights <- w_norm[i, ]
          output[i, indices] <- if (all(V == 0) && all(weights > 0)) {
            mean
          } else {
            .publication_product(mean, V, a$se[indices], b, weights, active, budget)
          }
        }
      }
    }
  }
  output
}