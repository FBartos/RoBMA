# Every reported law is a mixture of scaled scalar components. An exact
# point is always separate from the continuous density of the same term.
.prior_component <- function(law, mass = 1, multiplier = 1) {
  list(law = law, mass = unname(mass), multiplier = unname(multiplier))
}

# The prior probability that a gate has an effect. A closed total heterogeneity
# leaves no effect of the moderators that divide it.
.prior_inclusion <- function(model) {
  inclusion <- model$inclusion
  joint <- model$structured$budget$gate_prior
  if (!is.null(joint)) inclusion[joint$gates] <- BayesTools::bt_gate_inclusion(joint)[joint$gates]
  inclusion
}

# The prior of the total heterogeneity that the moderators divide
.total_prior <- function(a) {
  p <- a$budget$total_inclusion
  c(if (p < 1) list(.prior_component(prior("point", list(0)), mass = 1 - p)), list(.prior_component(a$budget$total, mass = p)))
}

.coordinate_prior <- function(a, key, conditional = FALSE, multiplier = 1) {
  alt <- a$priors[[key]]
  null <- a$nulls[[key]]
  if (!inherits(alt, "bt_law")) .invalid(paste("Unknown prior coordinate", key))
  expand <- function(law, mass) {
    lapply(BayesTools::bt_components(list(law)),function(part)
      .prior_component(part$laws[[1L]], mass * part$probability, multiplier))
  }
  if (is.null(null) && inherits(alt, "budget_law") && a$budget$total_inclusion < 1 && !conditional) {
    # A moderator without a gate is excluded with the total heterogeneity.
    p <- a$budget$total_inclusion
    return(c(list(.prior_component(prior("point", list(0)), 1 - p)), expand(alt, p)))
  }
  if (is.null(null) || conditional) return(expand(alt,1))
  probability <- .prior_inclusion(a$model)[[a$model$groups[[key]]]]
  c(expand(null,1-probability), expand(alt,probability))
}

# Deterministic integration in prior probability. Each dimension is an
# independent scalar source. Nodes are used only for the display curve.
.prior_nodes <- function(law, n = 48L) {
  if (is.numeric(law)) return(list(x = law, mass = 1))
  if (law$distribution == "point") return(list(x = law$lower, mass = 1))
  index <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  J[cbind(index, index + 1L)] <- index / sqrt(4 * index^2 - 1)
  rule <- eigen(J + t(J), symmetric = TRUE)
  # A smooth change of variables places more nodes near both endpoints.
  u <- (rule$values + 1) / 2
  p <- u^2 * (3 - 2*u)
  list(x = BayesTools::bt_quantile(law, p), mass = 6 * u * (1 - u) * rule$vectors[1L, ]^2)
}

.cross_nodes <- function(left, right, fun) {
  list(x = as.vector(outer(left$x, right$x, fun)), mass = as.vector(outer(left$mass, right$mass)))
}

.scale_curve <- function(law, nodes, label, singular = FALSE) {
  if (any(!is.finite(nodes$x) | nodes$x <= 0) || abs(sum(nodes$mass) - 1) > 1e-8) {
    .invalid("The prior scale distribution cannot be represented.")
  }
  list(distribution = "integrated", law = law, nodes = nodes, label = label,
       singular = singular, lower = if (law$lower >= 0) 0 else -Inf,
       upper = if (law$upper <= 0) 0 else Inf)
}

.integrated_values <- function(law, x, density) {
  nodes <- law$nodes
  centers <- if (is.null(law$centers)) rep(0, length(nodes$x)) else law$centers
  if (!density) {
    return(sum(BayesTools::bt_cdf(law$law, (x - centers) / nodes$x) * nodes$mass))
  }
  result <- numeric(length(x))
  for (start in seq.int(1L, length(nodes$x), by = 128L)) {
    use <- start:min(length(nodes$x), start + 127L)
    v <- as.vector(sweep(outer(x, centers[use], "-"), 2L, nodes$x[use], "/"))
    y <- exp(BayesTools::bt_log_density(law$law, v))
    result <- result + as.vector(matrix(y, nrow = length(x)) %*% (nodes$mass[use] / nodes$x[use]))
  }
  result
}

# Asymptotic behavior f_T(t) ~ coeff * |t - t_end|^(order - 1) at the finite
# lower or upper support endpoint of T = shift + slope * R.
.root_endpoint_asymptotic <- function(root, slope, shift, side = c("lower", "upper")) {
  side <- match.arg(side)
  raw_side <- if ((side == "upper") == (slope > 0)) "upper" else "lower"
  r_end <- if (raw_side == "upper") root$upper else root$lower
  if (!is.finite(r_end)) return(list(order = Inf, coeff = 0, raw_side = raw_side, r_end = r_end, log_c = NA_real_))
  dist <- root$distribution
  ord <- 1
  coeff <- NA_real_
  log_c <- NA_real_
  if (identical(dist, "beta") && ((raw_side == "upper" && r_end == 1) || (raw_side == "lower" && r_end == 0))) {
    a <- root$parameters$alpha
    b <- root$parameters$beta
    x0 <- 0.5 * (root$lower + root$upper)
    log_c <- BayesTools::bt_log_density(root, x0) - (a - 1) * log(x0) - (b - 1) * log1p(-x0)
    ord <- if (raw_side == "upper") b else a
    coeff <- exp(log_c)
  } else if (identical(dist, "gamma") && raw_side == "lower" && r_end == 0) {
    a <- root$parameters$shape
    rate <- root$parameters$rate
    x0 <- min(1, if (is.finite(root$upper)) 0.5 * root$upper else 1)
    log_c <- BayesTools::bt_log_density(root, x0) - (a - 1) * log(x0) + rate * x0
    ord <- a
    coeff <- exp(log_c)
  } else if (identical(dist, "weibull") && raw_side == "lower" && r_end == 0) {
    kw <- root$parameters$shape
    sc <- root$parameters$scale
    x0 <- min(1, if (is.finite(root$upper)) 0.5 * root$upper else 1)
    log_c <- BayesTools::bt_log_density(root, x0) - (kw - 1) * log(x0) + (x0 / sc)^kw
    ord <- kw
    coeff <- exp(log_c)
  } else if (identical(dist, "moment") && r_end == root$parameters$location) {
    ord <- 2 * root$parameters$order + 1
    coeff <- 0
  } else {
    ld <- BayesTools::bt_log_density(root, r_end)
    if (is.finite(ld)) {
      ord <- 1
      coeff <- exp(ld)
    } else if (ld == -Inf) {
      ord <- Inf
      coeff <- 0
    } else {
      ord <- 0.5
      coeff <- Inf
    }
  }
  scale_pow <- if (is.finite(ord)) abs(slope)^ord else 1
  list(order = ord, coeff = if (is.finite(ord)) coeff / scale_pow else 0,
       raw_side = raw_side, r_end = r_end, log_c = log_c)
}

# Exact one-sided upper limit lim_{y -> t_hi^-} f_Y(y) for Y = T * sqrt(U),
# where T ~ C_T (t_hi - t)^(gamma_T - 1) and -log(U) ~ C_S s^(b_sum - 1).
.beta_product_scale_upper_density <- function(root, slope, shift, alpha, beta) {
  t_ends <- sort(shift + slope * c(root$lower, root$upper))
  t_hi <- t_ends[2L]
  if (!is.finite(t_hi) || t_hi <= 0) return(0)
  asymp <- .root_endpoint_asymptotic(root, slope, shift, "upper")
  gamma_t <- asymp$order
  if (!is.finite(gamma_t)) return(0)
  b_sum <- sum(beta)
  expo <- gamma_t + b_sum - 1
  if (expo < -1e-12) return(Inf)
  if (expo > 1e-12) return(0)
  c_t <- asymp$coeff
  if (!is.finite(c_t)) return(if (is.infinite(c_t) && c_t > 0) Inf else 0)
  if (c_t <= 0) return(0)
  log_lim <- log(c_t) + b_sum * log(2 / t_hi) +
    sum(lgamma(alpha + beta) - lgamma(alpha)) + lgamma(gamma_t) - lgamma(gamma_t + b_sum)
  exp(log_lim)
}

# Exact root log density in t = shift + slope * r, avoiding 1 - delta cancellation
# at Beta endpoints when approaching a finite upper or lower support bound.
.eval_root_log_density_t <- function(root, slope, shift, t_val, asymp_hi = NULL,
                                     delta_hi = NULL, asymp_lo = NULL, delta_lo = NULL) {
  r_val <- (t_val - shift) / slope
  lt <- BayesTools::bt_log_density(root, r_val) - log(abs(slope))
  if (identical(root$distribution, "beta")) {
    a <- root$parameters$alpha
    b <- root$parameters$beta
    if (!is.null(delta_hi) && !is.null(asymp_hi) && is.finite(asymp_hi$log_c)) {
      use <- is.finite(delta_hi) & delta_hi > 0 & delta_hi < 1e-3 * abs(slope)
      if (any(use)) {
        dr <- delta_hi[use] / abs(slope)
        if (asymp_hi$raw_side == "upper" && asymp_hi$r_end == 1) {
          lt[use] <- asymp_hi$log_c + (a - 1) * log1p(-dr) + (b - 1) * log(dr) - log(abs(slope))
        } else if (asymp_hi$raw_side == "lower" && asymp_hi$r_end == 0) {
          lt[use] <- asymp_hi$log_c + (a - 1) * log(dr) + (b - 1) * log1p(-dr) - log(abs(slope))
        }
      }
    }
    if (!is.null(delta_lo) && !is.null(asymp_lo) && is.finite(asymp_lo$log_c)) {
      use <- is.finite(delta_lo) & delta_lo > 0 & delta_lo < 1e-3 * abs(slope)
      if (any(use)) {
        dr <- delta_lo[use] / abs(slope)
        if (asymp_lo$raw_side == "lower" && asymp_lo$r_end == 0) {
          lt[use] <- asymp_lo$log_c + (a - 1) * log(dr) + (b - 1) * log1p(-dr) - log(abs(slope))
        } else if (asymp_lo$raw_side == "upper" && asymp_lo$r_end == 1) {
          lt[use] <- asymp_lo$log_c + (a - 1) * log1p(-dr) + (b - 1) * log(dr) - log(abs(slope))
        }
      }
    }
  } else {
    if (!is.null(delta_hi) && !is.null(asymp_hi) && is.finite(asymp_hi$log_c)) {
      use <- is.finite(delta_hi) & delta_hi > 0 & delta_hi < 1e-6 * abs(slope) & !is.finite(lt)
      if (any(use) && is.finite(asymp_hi$order) && asymp_hi$coeff > 0) {
        lt[use] <- log(asymp_hi$coeff) + (asymp_hi$order - 1) * log(delta_hi[use])
      }
    }
    if (!is.null(delta_lo) && !is.null(asymp_lo) && is.finite(asymp_lo$log_c)) {
      use <- is.finite(delta_lo) & delta_lo > 0 & delta_lo < 1e-6 * abs(slope) & !is.finite(lt)
      if (any(use) && is.finite(asymp_lo$order) && asymp_lo$coeff > 0) {
        lt[use] <- log(asymp_lo$coeff) + (asymp_lo$order - 1) * log(delta_lo[use])
      }
    }
  }
  lt
}

# Build quantile-anchored, endpoint-split integration panels on s = 2 * log(T / at)
# shared by both density and CDF integration for Y = T * sqrt(U).
.beta_product_s_spec <- function(at, root, slope, shift, t_lo, t_hi, t_q_base, t_999) {
  s_lo <- if (t_lo > at) 2 * (log(t_lo) - log(at)) else 0
  s_hi <- if (is.finite(t_hi)) 2 * (log(t_hi) - log(at)) else Inf
  finite_cap <- if (is.finite(s_hi)) s_hi else {
    s_999 <- if (is.finite(t_999) && t_999 > at) 2 * (log(t_999) - log(at)) else s_lo + 4
    max(s_lo + 4, s_999)
  }
  t_cut <- max(at, t_lo)
  t_knots <- t_q_base[t_q_base > t_cut & t_q_base < t_hi]
  if (length(t_knots) < 3L) {
    p_cut <- BayesTools::bt_cdf(root, (t_cut - shift) / slope)
    p_ext <- if (slope > 0 && p_cut < 1 - 1e-15) {
      p_cut + (1 - p_cut) * c(0.05, 0.25, 0.5, 0.75, 0.95)
    } else if (slope < 0 && p_cut > 1e-15) {
      p_cut * c(0.05, 0.25, 0.5, 0.75, 0.95)
    } else numeric(0)
    if (length(p_ext)) {
      t_ext <- sort(unique(shift + slope * BayesTools::bt_quantile(root, p_ext)))
      t_knots <- sort(unique(c(t_knots, t_ext[is.finite(t_ext) & t_ext > t_cut & t_ext < t_hi])))
    }
  }
  extra <- if (length(t_knots)) 2 * (log(t_knots) - log(at)) else numeric(0)
  if (finite_cap - s_lo > 2) extra <- c(extra, s_lo + c(0.5, 2, 6, 16))
  tol_b <- 1e-12 * max(1, finite_cap - s_lo)
  extra <- extra[is.finite(extra) & extra > s_lo + tol_b & extra < finite_cap - tol_b]
  breaks <- sort(unique(c(s_lo, extra, finite_cap)))
  if (length(breaks) == 2L && is.finite(s_hi)) {
    breaks <- c(s_lo, 0.5 * (s_lo + s_hi), s_hi)
  }
  list(at = at, s_lo = s_lo, s_hi = s_hi, finite_cap = finite_cap, breaks = breaks)
}

# Evaluate the exact density of Y = T * sqrt(U) across a vector x >= 0, where
# T = shift + slope * R has continuous law `root` and U = prod Beta(alpha, beta).
# Integrating in s = 2 * log(T / at) = -log(u) gives
#   f_Y(at) = int_{s_lo}^{s_hi} exp(s / 2) * f_T(at * exp(s / 2)) * f_S(s) ds.
# Panels are always anchored at root prior quantiles (resolving concentrated
# roots regardless of total panel span), split when both endpoints are finite so
# left and right singularities are warped on separate panels, and batched across
# all evaluation points so the C++20 LogPhiSpline is built once per resolution.
.beta_product_scale_density <- function(law, x) {
  out <- numeric(length(x))
  if (!length(x)) return(out)
  root <- law$root
  slope <- law$slope
  shift <- law$shift
  red <- .reduce_beta_shapes(law$alpha, law$beta)
  alpha <- red$alpha
  beta <- red$beta

  t_ends <- sort(shift + slope * c(root$lower, root$upper))
  t_lo <- t_ends[1L]
  t_hi <- t_ends[2L]

  is_zero <- is.finite(x) & x == 0
  if (any(is_zero)) {
    splits <- Map(function(a, b) list(law = prior("beta", list(a, b)), reverse = FALSE), alpha, beta)
    state <- list(fixed = FALSE, law = root, slope = slope, shift = shift,
                  split = splits[[1L]],
                  secondary = if (length(splits) >= 2L) splits[[2L]] else NULL,
                  additional = if (length(splits) > 2L) splits[-(1:2)] else list())
    out[is_zero] <- if (length(splits) == 1L) .split_zero_density(state, 1L) else .multi_split_zero_density(state, 1L)
  }

  is_upper <- is.finite(t_hi) & is.finite(x) & x == t_hi
  if (any(is_upper)) {
    out[is_upper] <- .beta_product_scale_upper_density(root, slope, shift, alpha, beta)
  }

  idx_pos <- which(is.finite(x) & x > 0 & x < t_hi)
  if (!length(idx_pos)) return(out)

  b_sum <- sum(beta)
  q_s0 <- min(64, max(1, 2 / b_sum))
  asymp_lo <- .root_endpoint_asymptotic(root, slope, shift, "lower")
  asymp_hi <- .root_endpoint_asymptotic(root, slope, shift, "upper")
  q_lo <- if (is.finite(asymp_lo$order) && asymp_lo$order < 1) min(64, max(2, 2 / asymp_lo$order)) else 2
  q_hi <- if (is.finite(asymp_hi$order) && asymp_hi$order < 1) min(64, max(2, 2 / asymp_hi$order)) else 2

  q_base <- c(1e-9, 1e-6, 1e-4, 1e-2, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1 - 1e-4, 1 - 1e-6, 1 - 1e-9)
  t_q_base <- sort(unique(shift + slope * BayesTools::bt_quantile(root, q_base)))
  t_q_base <- t_q_base[is.finite(t_q_base) & t_q_base > t_lo & t_q_base < t_hi]
  t_999 <- sort(shift + slope * BayesTools::bt_quantile(root, c(0.001, 0.999)))[2L]

  specs <- lapply(x[idx_pos], .beta_product_s_spec, root = root, slope = slope, shift = shift,
                  t_lo = t_lo, t_hi = t_hi, t_q_base = t_q_base, t_999 = t_999)

  collect_nodes <- function(sub_ids, n) {
    gl <- .gl_unit_rule(n)
    m <- length(sub_ids)
    s_list <- vector("list", m)
    w_list <- vector("list", m)
    pos_list <- vector("list", m)
    at_list <- vector("list", m)
    dhi_list <- vector("list", m)
    dlo_list <- vector("list", m)
    for (j in seq_len(m)) {
      sp <- specs[[sub_ids[j]]]
      br <- sp$breaks
      nb <- length(br) - 1L
      has_inf <- !is.finite(sp$s_hi)
      n_pan <- nb + as.integer(has_inf)
      s_p <- numeric(n_pan * n)
      w_p <- numeric(n_pan * n)
      dhi_p <- rep(NA_real_, n_pan * n)
      dlo_p <- rep(NA_real_, n_pan * n)
      off <- 0L
      for (k in seq_len(nb)) {
        a_p <- br[k]
        b_p <- br[k + 1L]
        span <- b_p - a_p
        if (span <= 0) next
        slot <- (off + 1L):(off + n)
        d_s_lo_k <- NULL
        d_s_hi_k <- NULL
        if (k == 1L && sp$s_lo == 0 && q_s0 > 1) {
          s_k <- span * gl$x^q_s0
          ds_k <- span * q_s0 * gl$x^(q_s0 - 1)
          if (is.finite(sp$s_hi)) d_s_hi_k <- (sp$s_hi - b_p) + (b_p - s_k)
        } else if (k == 1L && sp$s_lo > 0) {
          d_s <- span * gl$x^q_lo
          s_k <- a_p + d_s
          ds_k <- span * q_lo * gl$x^(q_lo - 1)
          d_s_lo_k <- d_s
          if (is.finite(sp$s_hi)) d_s_hi_k <- (sp$s_hi - b_p) + (span - d_s)
        } else if (k == nb && is.finite(sp$s_hi)) {
          d_s <- span * gl$x^q_hi
          s_k <- b_p - d_s
          ds_k <- span * q_hi * gl$x^(q_hi - 1)
          d_s_hi_k <- d_s
          if (sp$s_lo > 0) d_s_lo_k <- (a_p - sp$s_lo) + (span - d_s)
        } else {
          d_l <- span * gl$x
          s_k <- a_p + d_l
          ds_k <- rep(span, n)
          if (is.finite(sp$s_hi)) d_s_hi_k <- (sp$s_hi - b_p) + (span - d_l)
          if (sp$s_lo > 0) d_s_lo_k <- (a_p - sp$s_lo) + d_l
        }
        s_p[slot] <- s_k
        w_p[slot] <- ds_k * gl$w
        if (!is.null(d_s_hi_k)) dhi_p[slot] <- t_hi * (-expm1(-0.5 * d_s_hi_k))
        if (!is.null(d_s_lo_k)) dlo_p[slot] <- t_lo * expm1(0.5 * d_s_lo_k)
        off <- off + n
      }
      if (has_inf) {
        slot <- (off + 1L):(off + n)
        u <- gl$x
        s_k <- sp$finite_cap + 2 * u / (1 - u)
        s_p[slot] <- s_k
        w_p[slot] <- (2 / (1 - u)^2) * gl$w
        if (sp$s_lo > 0) dlo_p[slot] <- t_lo * expm1(0.5 * (s_k - sp$s_lo))
        off <- off + n
      }
      if (off > 0L) {
        s_list[[j]] <- s_p[seq_len(off)]
        w_list[[j]] <- w_p[seq_len(off)]
        pos_list[[j]] <- rep.int(j, off)
        at_list[[j]] <- rep.int(sp$at, off)
        dhi_list[[j]] <- dhi_p[seq_len(off)]
        dlo_list[[j]] <- dlo_p[seq_len(off)]
      }
    }
    s_all <- unlist(s_list, use.names = FALSE)
    if (!length(s_all)) {
      return(list(s = numeric(0), base_log = numeric(0), pos = integer(0), m = m))
    }
    w_all <- unlist(w_list, use.names = FALSE)
    pos_all <- unlist(pos_list, use.names = FALSE)
    at_all <- unlist(at_list, use.names = FALSE)
    dhi_all <- unlist(dhi_list, use.names = FALSE)
    dlo_all <- unlist(dlo_list, use.names = FALSE)
    # Check support using s and stable endpoint distances rather than rounded
    # t_val <= t_hi (which can reject nodes whose positive delta_hi rounds
    # at * exp(0.5 * s) slightly above t_hi).
    t_raw <- at_all * exp(0.5 * s_all)
    in_hi <- if (is.finite(t_hi)) (is.finite(dhi_all) & dhi_all > 0) else is.finite(t_raw)
    in_lo <- if (is.finite(t_lo)) (is.na(dlo_all) & t_raw >= t_lo) | (is.finite(dlo_all) & dlo_all > 0) else is.finite(t_raw)
    ok <- is.finite(s_all) & s_all > 0 & is.finite(t_raw) & in_hi & in_lo & w_all > 0
    if (!any(ok)) {
      return(list(s = numeric(0), base_log = numeric(0), pos = integer(0), m = m))
    }
    t_val <- pmin(t_hi, pmax(t_lo, t_raw[ok]))
    lt <- .eval_root_log_density_t(root, slope, shift, t_val,
                                   asymp_hi = asymp_hi, delta_hi = dhi_all[ok],
                                   asymp_lo = asymp_lo, delta_lo = dlo_all[ok])
    base <- 0.5 * s_all[ok] + lt
    keep <- is.finite(base) & (base > -740)
    if (!any(keep)) {
      return(list(s = numeric(0), base_log = numeric(0), pos = integer(0), m = m))
    }
    idx <- which(ok)[keep]
    list(s = s_all[idx], base_log = base[keep] + log(w_all[idx]), pos = pos_all[idx], m = m)
  }

  sum_by_pos <- function(val, pos, m) {
    res <- numeric(m)
    if (!length(val)) return(res)
    fin <- is.finite(val)
    if (!any(fin)) return(res)
    agg <- rowsum(val[fin], pos[fin], reorder = FALSE)
    res[as.integer(rownames(agg))] <- agg[, 1L]
    res
  }

  # Evaluate 24-node and 48-node rules across all interior points in ONE C++ call,
  # escalating to 96 and 192 only for any points not yet settled within 1e-6.
  all_sub <- seq_along(idx_pos)
  b24 <- collect_nodes(all_sub, 24L)
  b48 <- collect_nodes(all_sub, 48L)
  n24 <- length(b24$s)
  n48 <- length(b48$s)
  if (n24 + n48 > 0L) {
    lp_both <- BayesTools::bt_beta_product_log_pdf(alpha, beta, c(b24$s, b48$s), log_scale = TRUE)
    d1 <- if (n24 > 0L) sum_by_pos(exp(b24$base_log + lp_both[seq_len(n24)]), b24$pos, length(all_sub)) else numeric(length(all_sub))
    d2 <- if (n48 > 0L) sum_by_pos(exp(b48$base_log + lp_both[(n24 + 1L):(n24 + n48)]), b48$pos, length(all_sub)) else numeric(length(all_sub))
  } else {
    d1 <- d2 <- numeric(length(all_sub))
  }

  ok12 <- is.finite(d1) & is.finite(d2) & abs(d2 - d1) <= 1e-6 * pmax(1, abs(d2))
  out[idx_pos[ok12]] <- d2[ok12]

  rem1_sub <- which(!ok12)
  if (length(rem1_sub)) {
    b96 <- collect_nodes(rem1_sub, 96L)
    d3 <- if (length(b96$s) > 0L) {
      lp96 <- BayesTools::bt_beta_product_log_pdf(alpha, beta, b96$s, log_scale = TRUE)
      sum_by_pos(exp(b96$base_log + lp96), b96$pos, length(rem1_sub))
    } else numeric(length(rem1_sub))
    ok23 <- is.finite(d3) & abs(d3 - d2[rem1_sub]) <= 1e-6 * pmax(1, abs(d3))
    out[idx_pos[rem1_sub[ok23]]] <- d3[ok23]

    rem2_sub <- rem1_sub[!ok23]
    d_prev <- d3[!ok23]
    if (length(rem2_sub)) {
      b192 <- collect_nodes(rem2_sub, 192L)
      d4 <- if (length(b192$s) > 0L) {
        lp192 <- BayesTools::bt_beta_product_log_pdf(alpha, beta, b192$s, log_scale = TRUE)
        sum_by_pos(exp(b192$base_log + lp192), b192$pos, length(rem2_sub))
      } else numeric(length(rem2_sub))
      ok34 <- is.finite(d4) & abs(d4 - d_prev) <= 1e-5 * pmax(1, abs(d4))
      out[idx_pos[rem2_sub[ok34]]] <- d4[ok34]
      rem2_sub <- rem2_sub[!ok34]
    }
    for (j in rem2_sub) {
      sp <- specs[[j]]
      at <- sp$at
      eval_s_one <- function(s, delta_hi = NULL, delta_lo = NULL) {
        res <- numeric(length(s))
        t_raw <- at * exp(0.5 * s)
        if (is.null(delta_hi) && is.finite(sp$s_hi)) {
          delta_hi <- t_hi * (-expm1(-0.5 * pmax(0, sp$s_hi - s)))
        }
        if (is.null(delta_lo) && sp$s_lo > 0) {
          delta_lo <- t_lo * expm1(0.5 * pmax(0, s - sp$s_lo))
        }
        in_hi <- if (is.finite(t_hi)) (is.finite(delta_hi) & delta_hi > 0) else is.finite(t_raw)
        in_lo <- if (is.finite(t_lo)) (if (is.null(delta_lo)) t_raw >= t_lo else (is.finite(delta_lo) & delta_lo > 0)) else is.finite(t_raw)
        ok <- is.finite(s) & s > 0 & is.finite(t_raw) & in_hi & in_lo
        if (!any(ok)) return(res)
        t_val <- pmin(t_hi, pmax(t_lo, t_raw[ok]))
        lt <- .eval_root_log_density_t(root, slope, shift, t_val,
                                       asymp_hi = asymp_hi, delta_hi = if (!is.null(delta_hi)) delta_hi[ok],
                                       asymp_lo = asymp_lo, delta_lo = if (!is.null(delta_lo)) delta_lo[ok])
        keep <- is.finite(lt) & (0.5 * s[ok] + lt > -740)
        if (!any(keep)) return(res)
        idx <- which(ok)[keep]
        ls <- BayesTools::bt_beta_product_log_pdf(alpha, beta, s[idx], log_scale = TRUE)
        val <- 0.5 * s[idx] + lt[keep] + ls
        fin <- is.finite(val)
        if (any(fin)) res[idx[fin]] <- exp(val[fin])
        res
      }
      verify_panel <- function(fn, lo, hi) {
        mid <- 0.5 * (lo + hi)
        v_whole <- stats::integrate(fn, lo, hi, rel.tol = 1e-8, abs.tol = 1e-12, subdivisions = 200L)$value
        v_split <- stats::integrate(fn, lo, mid, rel.tol = 1e-8, abs.tol = 1e-12, subdivisions = 200L)$value +
          stats::integrate(fn, mid, hi, rel.tol = 1e-8, abs.tol = 1e-12, subdivisions = 200L)$value
        if (!is.finite(v_whole) || !is.finite(v_split) ||
            abs(v_whole - v_split) > 1e-5 * max(1, abs(v_split))) {
          stop("panel_mismatch")
        }
        v_split
      }
      fallback <- tryCatch({
        br <- sp$breaks
        nb <- length(br) - 1L
        acc <- 0
        for (k in seq_len(nb)) {
          a_p <- br[k]; b_p <- br[k + 1L]; span <- b_p - a_p
          if (span <= 0) next
          if (k == 1L && sp$s_lo == 0 && q_s0 > 1) {
            acc <- acc + verify_panel(function(u) {
              s_k <- span * u^q_s0
              dhi <- if (is.finite(sp$s_hi)) t_hi * (-expm1(-0.5 * ((sp$s_hi - b_p) + (b_p - s_k)))) else NULL
              eval_s_one(s_k, delta_hi = dhi) * span * q_s0 * u^(q_s0 - 1)
            }, 0, 1)
          } else if (k == 1L && sp$s_lo > 0) {
            acc <- acc + verify_panel(function(u) {
              d_s <- span * u^q_lo
              dhi <- if (is.finite(sp$s_hi)) t_hi * (-expm1(-0.5 * ((sp$s_hi - b_p) + (span - d_s)))) else NULL
              eval_s_one(a_p + d_s, delta_hi = dhi, delta_lo = t_lo * expm1(0.5 * d_s)) * span * q_lo * u^(q_lo - 1)
            }, 0, 1)
          } else if (k == nb && is.finite(sp$s_hi)) {
            acc <- acc + verify_panel(function(u) {
              d_s <- span * u^q_hi
              dlo <- if (sp$s_lo > 0) t_lo * expm1(0.5 * ((a_p - sp$s_lo) + (span - d_s))) else NULL
              eval_s_one(b_p - d_s, delta_hi = t_hi * (-expm1(-0.5 * d_s)), delta_lo = dlo) * span * q_hi * u^(q_hi - 1)
            }, 0, 1)
          } else {
            acc <- acc + verify_panel(function(s) {
              dhi <- if (is.finite(sp$s_hi)) t_hi * (-expm1(-0.5 * ((sp$s_hi - b_p) + (b_p - s)))) else NULL
              dlo <- if (sp$s_lo > 0) t_lo * expm1(0.5 * ((a_p - sp$s_lo) + (s - a_p))) else NULL
              eval_s_one(s, delta_hi = dhi, delta_lo = dlo)
            }, a_p, b_p)
          }
        }
        if (!is.finite(sp$s_hi)) {
          acc <- acc + verify_panel(function(u) {
            s_k <- sp$finite_cap + 2 * u / (1 - u)
            dlo <- if (sp$s_lo > 0) t_lo * expm1(0.5 * (s_k - sp$s_lo)) else NULL
            eval_s_one(s_k, delta_lo = dlo) * 2 / (1 - u)^2
          }, 0, 1)
        }
        acc
      }, error = function(e) NA_real_)
      if (!is.finite(fallback)) {
        .density_stop("A nested prior density did not converge across resolutions.", kind = "method")
      }
      out[idx_pos[j]] <- fallback
    }
  }
  out
}

.beta_product_scale_density_one <- function(law, at) {
  .beta_product_scale_density(law, at)[1L]
}

.beta_product_scale_range <- function(law) {
  root <- law$root
  slope <- law$slope
  shift <- law$shift
  t_q <- sort(shift + slope * BayesTools::bt_quantile(root, c(0.001, 0.999)))
  hi <- max(0, t_q[2L])
  if (!is.finite(hi) || hi <= 0) return(c(0, 1))
  lo <- if (length(law$alpha) == 1L) {
    max(0, t_q[1L]) * sqrt(stats::qbeta(0.001, law$alpha[1L], law$beta[1L]))
  } else if (.is_iid_beta_one(law$alpha, law$beta)) {
    max(0, t_q[1L]) * exp(-0.5 * stats::qgamma(0.999, length(law$alpha), law$alpha[1L]))
  } else {
    max(0, t_q[1L]) * sqrt(prod(stats::qbeta(0.01, law$alpha, law$beta)))
  }
  c(max(0, lo), hi)
}

.bt_linear_curve_range <- function(law) {
  cont_cdf <- function(x) {
    p <- BayesTools::bt_linear_partition(law$model, law$weights, x,
                                         conditional = law$conditional, event = law$event)[1L]
    if (length(law$atom_locs)) {
      p <- p - sum(law$atom_probs[law$atom_locs < x])
    }
    p / law$cont_mass
  }
  lo_b <- if (is.finite(law$lower)) law$lower else {
    v <- -1
    while (cont_cdf(v) > 5e-4 && v > -1e6) v <- 2 * v
    v
  }
  hi_b <- if (is.finite(law$upper)) law$upper else {
    v <- 1
    while (cont_cdf(v) < 1 - 5e-4 && v < 1e6) v <- 2 * v
    v
  }
  find_q <- function(target, fallback) {
    f_lo <- cont_cdf(lo_b) - target
    f_hi <- cont_cdf(hi_b) - target
    if (!is.finite(f_lo) || !is.finite(f_hi) || f_lo * f_hi > 0) return(fallback)
    tol <- 1e-10 * max(1, hi_b - lo_b)
    stats::uniroot(function(x) cont_cdf(x) - target, c(lo_b, hi_b), tol = tol)$root
  }
  valid_density <- function(x) {
    d <- tryCatch(BayesTools::bt_linear_density(law$model, law$weights, x,
                                                conditional = law$conditional, event = law$event)$density,
                  error = function(e) NA_real_)
    length(d) == 1L && is.finite(d)
  }
  q_lo <- find_q(0.001, lo_b)
  q_hi <- find_q(0.999, hi_b)
  if (is.finite(law$lower) && valid_density(law$lower)) q_lo <- law$lower
  if (is.finite(law$upper) && valid_density(law$upper)) q_hi <- law$upper
  span <- max(1e-8, hi_b - lo_b)
  if (!valid_density(q_lo)) {
    for (step in c(1e-8, 1e-6, 1e-4, 1e-2)) {
      cand <- q_lo + step * span
      if (cand < q_hi && valid_density(cand)) { q_lo <- cand; break }
    }
  }
  if (!valid_density(q_hi)) {
    for (step in c(1e-8, 1e-6, 1e-4, 1e-2)) {
      cand <- q_hi - step * span
      if (cand > q_lo && valid_density(cand)) { q_hi <- cand; break }
    }
  }
  c(q_lo, q_hi)
}

.bt_linear_prior_parts <- function(model, active, event, conditional) {
  part <- BayesTools::bt_linear_partition(model, active, numeric(0), conditional = conditional,
                                          event = event, separate_atoms = TRUE,
                                          eval_weights = list(active))
  out <- list()
  atom_locs <- numeric(0)
  atom_probs <- numeric(0)
  if (length(part$atoms)) {
    locs <- vapply(part$atoms, function(at) at$values[[1L]], numeric(1))
    probs <- vapply(part$atoms, function(at) at$probability, numeric(1))
    u_locs <- unique(locs)
    for (u in u_locs) {
      m <- sum(probs[locs == u])
      if (m > 0) {
        out[[length(out) + 1L]] <- .prior_component(prior("point", list(u)), mass = m)
        atom_locs <- c(atom_locs, u)
        atom_probs <- c(atom_probs, m)
      }
    }
  }
  p_cont <- part$continuous[1L]
  if (p_cont > 0) {
    supp <- BayesTools::bt_continuous_support(model, active, conditional, event, connected = FALSE)
    singular <- FALSE
    if (supp[1L] <= 0 && supp[2L] >= 0) {
      p0 <- tryCatch(BayesTools::bt_linear_probability(model, active, 0,
                                                       conditional = conditional, event = event),
                     error = function(e) NULL)
      singular <- !is.null(p0) && is.infinite(p0$density)
    }
    law <- list(
      distribution = "bt_linear",
      model = model,
      weights = active,
      conditional = conditional,
      event = event,
      cont_mass = p_cont,
      atom_locs = atom_locs,
      atom_probs = atom_probs,
      lower = supp[1L],
      upper = supp[2L],
      singular = singular,
      label = if (any(names(active) %in% model$structured$budget$ids)) "part of the total heterogeneity" else "ordered linear projection"
    )
    out[[length(out) + 1L]] <- .prior_component(law, mass = p_cont)
  }
  out
}

.curve_range <- function(law) {
  if (law$distribution == "bt_linear") return(.bt_linear_curve_range(law))
  if (law$distribution == "beta_product_scale") return(.beta_product_scale_range(law))
  if (law$distribution == "scale_shift") {
    t_q <- BayesTools::bt_quantile(law$law, c(0.001, 0.999))
    s_q <- stats::qnorm(c(0.001, 0.999), law$center, law$width)
    return(c(max(0, t_q[1L] * exp(s_q[1L])), t_q[2L] * exp(s_q[2L])))
  }
  if (law$distribution == "direction") return(c(.001, .999))
  if (law$distribution == "rotation") return(c(-.999, .999))
  if (law$distribution == "product") return(c(.001, .999))
  if (law$distribution == "mapped") {
    limits <- .curve_range(law$law)
    if (law$type %in% c("log", "square") && limits[1L] == 0 && inherits(law$law, "bt_law")) {
      limits[1L] <- BayesTools::bt_quantile(law$law, .001)
    }
    forward <- switch(law$type, sqrt = sqrt, exp = exp, log = log, square = function(v) v^2, affine = identity)
    return(range(law$offset + law$multiplier * forward(limits)))
  }
  if (law$distribution == "integrated") {
    endpoints <- outer(BayesTools::bt_quantile(law$law, c(.001, .999)), law$nodes$x)
    if (!is.null(law$centers)) endpoints <- sweep(endpoints, 2L, law$centers, "+")
    bounds <- range(endpoints)
    return(vapply(c(.01, .99), function(p) {
      stats::uniroot(function(x) .integrated_values(law, x, FALSE) - p, bounds, tol = 1e-6)$root
    }, 0))
  }
  if (inherits(law, "bt_law")) {
    limits <- BayesTools::bt_law_range(law, coverage = 0.999, tail_iqr = 4)$limits
    sup <- c(law$lower, law$upper)
    for (i in 1:2) {
      bound <- sup[i]
      if (is.finite(bound) && is.finite(BayesTools::bt_log_density(law, bound))) {
        if (abs(limits[i] - bound) <= 0.05 * max(1, diff(limits))) limits[i] <- bound
      }
    }
    return(limits)
  }
  q <- switch(law$distribution,
    cauchy = , t = , gamma = , invgamma = , moment = , invmoment = 0.01,
    0.001
  )
  limits <- BayesTools::bt_quantile(law, c(q, 1 - q))
  for (i in 1:2) {
    bound <- c(law$lower, law$upper)[i]
    if (is.finite(bound) && is.finite(BayesTools::bt_log_density(law, bound))) limits[i] <- bound
  }
  limits
}

.project_shrinkage <- function(law, unit, weights) {
  size <- length(unit$ids)
  width <- sqrt(sum(weights^2)) * law$multiplier
  if (law$family == "ridge") {
    if (is.numeric(law$scale)) return(prior("normal", list(0, law$scale * width)))
    scale <- law$scale
    if (scale$distribution == "invchi" && scale$lower == 0 && scale$upper == Inf) {
      return(prior("t", list(0, scale$parameters$scale * width, scale$parameters$df)))
    }
  }
  n <- if (!is.null(law$slab_scale) && !is.numeric(law$scale)) 20L else 48L
  nodes <- .prior_nodes(law$scale, n)
  singular <- !is.numeric(law$scale) && law$scale$lower == 0 &&
    BayesTools::bt_log_density(law$scale, 0) > -Inf
  if (law$family == "lasso") {
    local <- .prior_nodes(prior("gamma", list((size + 1) / 2, .5)), n)
    nodes <- .cross_nodes(nodes, local, function(g, l) g * sqrt(l))
  } else if (law$family == "horseshoe") {
    nodes <- .cross_nodes(nodes, .prior_nodes(prior("cauchy", list(0, 1), list(0, Inf)), n), "*")
    singular <- TRUE
    if (!is.null(law$slab_scale)) {
      slab <- prior("invgamma", list(law$slab_df / 2, law$slab_scale^2 * law$slab_df / 2))
      nodes <- .cross_nodes(nodes, .prior_nodes(slab, n), function(x, v) 1 / sqrt(1/v + x^-2))
    }
  }
  .scale_curve(prior("normal", list(0, width)), nodes, law$family, singular)
}

# A contrast of increments whose shares do not matter is a multiple of the total.
.project_ordered <- function(unit, weights) {
  value <- BayesTools::bt_ordered_contrast(unit, weights)$weights
  if (value == 0) return(.prior_component(prior("point", list(0))))
  .prior_component(unit$law$total, multiplier = value)
}

.linear_prior <- function(a, W, event, conditional, dynamic = NULL) {
  result <- lapply(seq_len(nrow(W)), function(i) {
    weights <- .contrast_row(W, i)
    active <- weights[weights != 0]
    if (!length(active)) return(list(.prior_component(prior("point", list(0)))))
    ids <- names(active)
    if (any(ids %in% names(dynamic))) {
      return(list(.prior_component(.dynamic_prior(a, weights, dynamic))))
    }
    if (any(ids %in% a$budget$ids)) return(.bt_linear_prior_parts(a$model, active, event, conditional))
    joint <- function(laws) vapply(laws[ids], inherits, logical(1), "structured_law")
    structured <- joint(a$priors) | (!conditional & joint(a$nulls))
    if (any(structured)) {
      ord_only <- all(vapply(ids[structured], function(id) {
        lp <- a$priors[[id]]
        ln <- a$nulls[[id]]
        ok_p <- !inherits(lp, "structured_law") || identical(lp$distribution, "ordered")
        ok_n <- is.null(ln) || !inherits(ln, "structured_law") || identical(ln$distribution, "ordered")
        ok_p && ok_n
      }, logical(1)))
      if (ord_only) {
        # Keep exact scalar bt_law display for single-unit constant/fixed-share ordered totals;
        # use exact BayesTools::bt_linear_density for random-share levels and multi-term combinations.
        owners_ord <- unique(a$model$groups[ids])
        ord_info <- .ordered_contrast_info(a$model, active)
        if (!is.null(ord_info) || length(owners_ord) > 1L) {
          return(.bt_linear_prior_parts(a$model, active, event, conditional))
        }
      }
      owners <- unique(a$model$groups[ids])
      if (length(owners) != 1L) .unsupported("A projection over several structured priors")
      parts <- .coordinate_prior(a, ids[1L], conditional)
      for (k in seq_along(parts)) {
        law <- parts[[k]]$law
        if (inherits(law, "structured_law")) {
          units <- Filter(function(unit) unit$term == owners && any(unit$ids %in% ids) &&
            isTRUE(unit$null) == (k < length(parts)), a$model$structured$units)
          if (length(units) != 1L) .unsupported("A contrast across separate shrinkage units or ordered slices")
          projected <- if (law$distribution == "ordered") {
            .project_ordered(units[[1L]], active)
          } else .prior_component(.project_shrinkage(law, units[[1L]], active))
        } else if (length(active) == 1L) {
          projected <- .prior_component(law, multiplier = active[1L])
        } else if (law$distribution == "point") {
          projected <- .prior_component(prior("point", list(sum(active) * law$lower)))
        } else if (law$distribution == "normal" && law$lower == -Inf && law$upper == Inf) {
          projected <- .prior_component(prior("normal", list(sum(active) * law$parameters$mean,
                                                            sqrt(sum(active^2)) * law$parameters$sd)))
        } else .unsupported("A dispersed null distribution across a structured contrast")
        projected$mass <- parts[[k]]$mass
        parts[[k]] <- projected
      }
      return(parts)
    }
    if (length(active) == 1L) return(.coordinate_prior(a, names(active), conditional, active[[1L]]))
    law <- BayesTools::bt_linear_law(a$model, active, conditional = conditional, event = event)
    lapply(seq_len(nrow(law)), function(j) {
      component <- if (law$sd[j] == 0) prior("point", list(law$mean[j])) else
        prior("normal", list(law$mean[j], law$sd[j]))
      .prior_component(component, law$probability[j])
    })
  })
  setNames(result, rownames(W))
}

.square_singular_zero <- function(law) {
  if (identical(law$distribution, "beta_product_scale")) {
    return(isTRUE(is.infinite(law$zero_d2)))
  }
  if (isTRUE(law$singular)) return(TRUE)
  if (is.null(law$lower) || is.null(law$upper) || law$lower > 0 || law$upper <= 0) return(FALSE)
  if (inherits(law, "bt_law")) {
    dist <- law$distribution
    if (dist %in% c("gamma", "weibull")) return(isTRUE(law$parameters$shape < 2))
    if (identical(dist, "beta")) return(law$lower == 0 && isTRUE(law$parameters$alpha < 2))
    if (dist %in% c("invgamma", "lognormal", "moment")) return(FALSE)
    ld0 <- tryCatch(BayesTools::bt_log_density(law, 0), error = function(e) -Inf)
    return(is.finite(ld0) || (is.infinite(ld0) && ld0 > 0))
  }
  y0 <- tryCatch(.prior_pdf(law, 0), error = function(e) NA_real_)
  length(y0) == 1L && !is.na(y0) && (y0 > 0)
}

# A monotone one-dimensional map has an analytic Jacobian. Keep these
# descriptors local to display preparation. Plot records remain data only.
.mapped_prior <- function(law, type, multiplier = 1, offset = 0) {
  forward <- switch(type, sqrt = sqrt, exp = exp, log = log, affine = identity, square = function(v) v^2)
  limits <- offset + multiplier * forward(c(law$lower, law$upper))
  if (law$distribution == "point") return(prior("point", list(limits[1L])))
  singular <- if (identical(type, "square")) {
    .square_singular_zero(law)
  } else {
    isTRUE(law$singular)
  }
  singular_upper <- if (multiplier > 0 && type %in% c("sqrt", "square", "affine", "exp", "log")) {
    isTRUE(law$singular_upper)
  } else FALSE
  inner <- .prior_label(law)
  if (grepl(" [*+-] ", inner)) inner <- paste0("(", inner, ")")
  list(distribution = "mapped", law = law, type = type, multiplier = multiplier, offset = offset,
       singular = singular, singular_upper = singular_upper,
       lower = min(limits), upper = max(limits), label = if (type == "affine") inner else paste(type, "of", inner))
}

.mapped_density <- function(law, x) {
  u <- (x - law$offset) / law$multiplier
  y <- numeric(length(u))
  use <- x >= law$lower & x <= law$upper
  if (law$type == "exp") use <- use & u > 0
  if (!any(use)) return(y)
  u_use <- u[use]
  if (identical(law$type, "square") && identical(law$law$distribution, "beta_product_scale") && any(u_use == 0)) {
    zero_u <- u_use == 0
    out_u <- numeric(length(u_use))
    out_u[zero_u] <- law$law$zero_d2 / abs(law$multiplier)
    pos_u <- !zero_u
    if (any(pos_u)) {
      inv <- sqrt(u_use[pos_u])
      out_u[pos_u] <- .prior_pdf(law$law, inv) / (2 * inv * abs(law$multiplier))
    }
    y[use] <- out_u
    return(y)
  }
  inverse <- switch(law$type, sqrt = u_use^2, exp = log(u_use), log = exp(u_use), square = sqrt(u_use), affine = u_use)
  jacobian <- switch(law$type, sqrt = 2*u_use, exp = 1/u_use, log = exp(u_use), square = 1/(2*sqrt(u_use)), affine = 1)
  y[use] <- .prior_pdf(law$law, inverse) * jacobian / abs(law$multiplier)
  y
}

.prior_pdf <- function(law, x) {
  switch(law$distribution,
         bt_linear = BayesTools::bt_linear_density(law$model, law$weights, x,
                                                   conditional = law$conditional,
                                                   event = law$event, tails = FALSE)$density / law$cont_mass,
         integrated = .integrated_values(law, x, TRUE),
         beta_product_scale = .beta_product_scale_density(law, x),
         scale_shift = vapply(x, function(at) {
           .scale_shift_law_prob(law$law, law$center, law$width, at, need = "density")[["density"]]
         }, 0),
         direction = .direction_density(law, x),
         rotation = vapply(x, function(at) .rotation_probability(law$state, at)$density, 0),
         mapped = .mapped_density(law, x), product = .fraction_density(law, x),
         exp(BayesTools::bt_log_density(law, x)))
}

# The log-SD intercept in original predictor units adds the centering
# shift from the log-linear slopes. Preserve the points of each gate state.
.scale_prior <- function(a, label, standardized, conditional, root = NULL) {
  logged <- label == "log_tau_intercept"
  d <- if (is.null(root)) a$scale else root$design
  if (logged && is.null(d)) .invalid("A log-scale intercept needs a scale regression.")
  id <- if (is.null(root)) "tau" else root$id
  if (id %in% a$budget$ids) return(.bt_linear_prior_parts(a$model, stats::setNames(1, id), id, conditional))
  terms <- .coordinate_prior(a, id, conditional)
  slopes <- data.frame(probability = 1, mean = 0, sd = 0)
  if (!standardized && !is.null(d) && length(d$ids) > 1L) {
    weights <- .contrast_row(.scale_origin(d), 1L)
    if (any(weights != 0)) slopes <- BayesTools::bt_linear_law(a$model, weights, conditional = FALSE)
  }
  result <- list()
  for (part in terms) for (j in seq_len(nrow(slopes))) {
    law <- part$law
    center <- slopes$mean[j]
    width <- slopes$sd[j]
    multiple <- 1
    if (law$distribution == "point" && law$lower == 0) {
      if (logged) next
    } else if (width == 0) {
      if (logged) law <- .mapped_prior(law, "log", offset = center) else multiple <- exp(center)
    } else if (law$distribution == "point") {
      law <- prior(if (logged) "normal" else "lognormal", list(log(law$lower) + center, width))
    } else if (identical(law$distribution, "lognormal") && law$lower == 0 && law$upper == Inf) {
      law <- prior(if (logged) "normal" else "lognormal",
                   list(law$parameters$meanlog + center, sqrt(law$parameters$sdlog^2 + width^2)))
    } else {
      law <- list(distribution = "scale_shift", label = "original-unit SD intercept",
                  law = law, center = center, width = width, lower = 0, upper = Inf)
      if (logged) law <- .mapped_prior(law, "log")
    }
    result[[length(result) + 1L]] <- .prior_component(law, part$mass * slopes$probability[j], multiple)
  }
  if (!length(result)) .invalid("The log standard deviation is undefined in every model.")
  .weight_parts(result, 1 / sum(vapply(result, function(part) part$mass, 0)))
}

# Separate the coefficient contribution from its state source. Conditional
# on that source a combination of independent normals is Gaussian.
.dynamic_prior <- function(a, weights, dynamic) {
  active <- weights[weights != 0]
  dependent <- intersect(names(active), names(dynamic))
  sources <- unique(unname(dynamic[dependent]))
  if (length(sources) != 1L || sources %in% names(active) ||
      any(c(names(active), sources) %in% names(a$nulls))) {
    .unsupported("A prior product involving several dependent sources or gate states")
  }
  moments <- function(ids) {
    mean <- variance <- 0
    for (id in ids) {
      law <- a$priors[[id]]
      if (law$distribution == "point") mean <- mean + active[[id]] * law$lower else {
        if (law$distribution != "normal" || is.finite(law$lower) || is.finite(law$upper)) {
          .unsupported("A stochastic product outside the Gaussian coefficient family")
        }
        mean <- mean + active[[id]] * law$parameters$mean
        variance <- variance + (active[[id]] * law$parameters$sd)^2
      }
    }
    list(mean = mean, variance = variance)
  }
  constant <- moments(setdiff(names(active), dependent))
  variable <- moments(dependent)
  source <- a$priors[[sources]]
  if (constant$variance == 0 && variable$variance == 0) {
    if (variable$mean == 0) return(prior("point", list(constant$mean)))
    return(.mapped_prior(source, "affine", variable$mean, constant$mean))
  }
  rule <- .prior_nodes(source, 128L)
  centers <- constant$mean + rule$x * variable$mean
  rule$x <- sqrt(constant$variance + rule$x^2 * variable$variance)
  if (all(rule$x == 0)) return(prior("point", list(constant$mean)))
  product <- .scale_curve(prior("normal", list(0, 1)), rule, "stochastic coefficient product")
  product$centers <- centers
  product
}
