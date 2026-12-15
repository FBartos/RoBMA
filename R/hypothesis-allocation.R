# Compile a scalar selector from the same declared paths as the fitted
# covariance. A step refers to one member of a Dirichlet split. Never infer
# its sibling set, parent or inclusion event from posterior values.
.allocation_axis <- function(a) {
  path <- a$mv$component_plan$paths
  if (!length(path) || !is.null(a$component_scale)) return(NULL)
  mv <- a$mv
  axes <- list()
  for (key in names(path)) {
    steps <- path[[key]]
    for (i in seq_along(steps)) {
      s <- steps[[i]]
      gate <- s$gate
      if (!length(mv$component_plan$gates) && key %in% names(mv$switches)) {
        # An automatic nested formula switches as a whole. A user-defined
        # allocation across independent blocks keeps a gate at each leaf.
        at <- if (steps[[1L]]$id == "top") 1L else length(steps)
        if (i == at) gate <- mv$switches[[key]]
      }
      entry <- axes[[s$id]]
      if (is.null(entry)) {
        entry <- list(id = s$id, name = s$name, prefix = steps[seq_len(i - 1L)],
                      multiplier = s$multiplier, alpha = numeric(), gates = character(),
                      labels = character(), redistribute = FALSE)
      }
      label <- s$label
      if (is.null(label)) label <- if (s$id == "top") mv$component_names[s$index] else key
      entry$labels[s$index] <- label
      entry$alpha[s$index] <- s$alpha
      entry$gates[s$index] <- if (is.null(gate)) "" else gate
      if (!is.null(gate) && identical(mv$component_plan$gates[[gate]]$action, "redistribute")) {
        entry$redistribute <- TRUE
      }
      axes[[s$id]] <- entry
    }
  }
  for (id in names(axes)) {
    k <- length(axes[[id]]$alpha)
    axes[[id]]$order <- seq_len(k)
    axes[[id]]$ids <- if (k > 1L) paste0(id, "share", seq_len(k - 1L)) else character()
  }

  # A split's total includes the shares allocated by its ancestors.
  # A split-qualified proportion is local to that split. Unqualified
  # block proportions instead refer to the full retained variance.
  selectors <- list()
  add <- function(name, path, total = NULL, proportion = FALSE, local = FALSE, global = FALSE) {
    selectors[[name]] <<- list(path = path, total = total, proportion = proportion,
                               local = local, global = global)
  }
  root <- names(axes)[1L]
  add("tau_total", list(), root, global = TRUE)
  add("tau2_total", list(), root, global = TRUE)
  for (key in names(path)) {
    for (field in c("tau", "tau2", "tau2_prop")) {
      add(paste0(field, "(", key, ")"), path[[key]], proportion = field == "tau2_prop",
          global = field == "tau2_prop")
    }
  }
  for (entry in axes) {
    if (!is.null(entry$name)) {
      for (field in c("tau_total", "tau2_total")) {
        add(paste0(entry$name, ": ", field), entry$prefix, entry$id)
      }
      for (j in seq_along(entry$labels)) {
        step <- list(id = entry$id, index = j)
        add(paste0(entry$name, ": tau2_prop(", entry$labels[j], ")"),
            c(entry$prefix, list(step)), proportion = TRUE, local = TRUE)
      }
    }
    # Expose an intermediate or named parent without confusing it with
    # a leaf that happens to have the same spelling.
    for (j in seq_along(entry$labels)) {
      label <- entry$labels[j]
      if (is.na(label) || label %in% names(path)) next
      step <- list(id = entry$id, index = j)
      for (field in c("tau", "tau2", "tau2_prop")) {
        add(paste0(field, "(", label, ")"), c(entry$prefix, list(step)),
            proportion = field == "tau2_prop", global = field == "tau2_prop")
      }
    }
  }
  list(path = path, axes = axes, root = root, selectors = selectors)
}

# Multiplying independent variance shares leaves one SD coordinate for
# replacement. All other shares retain their fitted values. The third
# split and deeper support region tests without claiming a point density.
.append_share <- function(state, share) {
  if (is.null(share) || state$fixed && state$shift == 0) return(state)
  if (is.null(state$split)) state$split <- share else if (is.null(state$secondary)) {
    state$secondary <- share
  } else state$additional <- c(state$additional, list(share))
  state$fixed <- FALSE
  state
}

.allocation_cases <- function(a, tree, selector) {
  definition <- tree$selectors[[selector]]
  if (is.null(definition)) .invalid("Unknown variance allocation target.")
  axes <- tree$axes
  prop <- definition$proportion
  steps <- definition$path
  terminal <- definition$total
  root <- tree$root
  ids <- vapply(steps, function(s) s$id, "")
  relevant <- unique(c(ids, terminal))
  if (definition$global) {
    dimensions <- vapply(tree$path, function(path) prod(vapply(path, function(s) s$multiplier, 0)), 0)
    # Sums of shares over a partition are beta distributed. A partially
    # removed descendant changes the denominator by a random amount.
    child_gate <- any(vapply(axes[setdiff(names(axes), root)], function(x) any(nzchar(x$gates)), logical(1)))
    if (length(unique(dimensions)) != 1L || child_gate) {
      .density_stop("The retained total mixes different scale paths or lower-level gates. Select a block SD or a local split.", kind = "method")
    }
  }
  gates <- unlist(lapply(axes[relevant], function(x) x$gates), use.names = FALSE)
  gates <- unique(gates[nzchar(gates)])
  if (!is.null(a$nulls$tau)) gates <- c(gates, "tau")
  if (length(gates) > 12L) .density_stop("More than 4096 allocation states require a smaller target.", kind = "method")
  inclusion <- a$model$inclusion[gates]
  zero <- prior("point", list(0))
  active_axis <- function(axis, enabled) !nzchar(axis$gates) | axis$gates %in% enabled
  cases <- lapply(seq_len(2^length(gates)), function(k) {
    on <- bitwAnd(k - 1L, bitwShiftL(1L, seq_along(gates) - 1L)) != 0L
    enabled <- gates[on]
    probability <- prod(ifelse(on, inclusion, 1 - inclusion))
    rows <- if (is.null(a$draws)) logical() else if (!length(gates)) rep(TRUE, nrow(a$draws)) else {
      rowSums(sweep(a$events[, gates, drop = FALSE], 2L, on, "!=")) == 0L
    }
    included <- !"tau" %in% gates || "tau" %in% enabled
    law <- if (included) a$priors$tau else a$nulls$tau
    if (prop && law$upper == 0) return(NULL)
    value <- if (prop) prior("point", list(1)) else law
    multiplier <- if (definition$global && !prop) dimensions[1L] else 1
    shares <- list()
    positive <- TRUE
    for (j in seq_along(steps)) {
      step <- steps[[j]]
      axis <- axes[[step$id]]
      active <- active_axis(axis, enabled)
      if (!any(active) && prop) return(NULL)
      if (!active[step$index]) {
        if (prop && definition$local && j < length(steps)) return(NULL)
        positive <- FALSE
        break
      }
      if (prop && definition$local && j < length(steps)) next
      if (!prop) multiplier <- multiplier * axis$multiplier
      normalize <- axis$redistribute || (prop && (definition$local || step$id == root))
      subset <- if (normalize) which(active) else seq_along(active)
      if (length(subset) > 1L) {
        shares[[length(shares) + 1L]] <- .allocation_share(axis, step$index, subset)
      }
    }
    if (positive && !is.null(terminal)) {
      axis <- axes[[terminal]]
      active <- active_axis(axis, enabled)
      positive <- any(active)
      if (!definition$global) multiplier <- multiplier * axis$multiplier
      if (positive && !all(active) && !axis$redistribute) {
        shares[[length(shares) + 1L]] <- .allocation_share(axis, which(active))
      }
    }
    if (!positive) value <- zero
    condition <- if (prop) all(on) else included && positive
    state <- .scalar_case("tau", value, rows, probability, condition, slope = sqrt(unname(multiplier)))
    for (split in shares) state <- .append_share(state, split)
    state
  })
  cases <- Filter(Negate(is.null), cases)
  # A single proportion is directly beta-distributed, including its
  # correct one-sided density at either boundary.
  squared <- startsWith(sub("^.*: ", "", selector), "tau2")
  if (prop && all(vapply(cases, function(s) is.null(s$secondary), logical(1)))) {
    squared <- FALSE
    cases <- lapply(cases, function(s) {
      if (s$fixed) return(s)
      part <- .scalar_case(s$split$id, s$split$law, s$rows, s$probability, s$include)
      part$allocation <- s$split
      part
    })
  }
  list(weights = setNames(1, selector), gate = selector, term = selector, component = "random",
       power = if (squared) 2L else 1L, cases = cases, offset = 0)
}

# Products of independent uniform shares have minus-log Gamma laws. With
# a continuous affine scale T = shift + slope * R, condition on T and integrate
# on its probability axis.
.uniform_product <- function(state, at, n) {
  if (at < 0) return(list(density = 0, below = 0, above = 1, atom = 0))
  if (at == 0) {
    return(list(density = .multi_split_zero_density(state, 1L), below = 0, above = 1, atom = 0))
  }
  if (state$slope == 0) {
    if (at >= state$shift) return(list(density = 0, below = 1, above = 0, atom = 0))
    h <- 2 * log(state$shift / at)
    return(list(density = 2 * stats::dgamma(h, n) / at,
                below = stats::pgamma(h, n, lower.tail = FALSE), above = stats::pgamma(h, n), atom = 0))
  }
  r_cut <- (at - state$shift) / state$slope
  if (state$slope > 0) {
    p_lo <- BayesTools::bt_cdf(state$law, r_cut)
    p_hi <- 1
    base_below <- p_lo
  } else {
    p_lo <- 0
    p_hi <- BayesTools::bt_cdf(state$law, r_cut)
    base_below <- 1 - p_hi
  }
  if (p_hi <= p_lo) return(list(density = 0, below = 1, above = 0, atom = 0))
  moment <- function(what) {
    f <- function(p) {
      T_val <- state$shift + state$slope * BayesTools::bt_quantile(state$law, p)
      h <- 2 * log(T_val / at)
      if (what == "density") 2 * stats::dgamma(h, n) / at else stats::pgamma(h, n, lower.tail = what == "above")
    }
    tryCatch(stats::integrate(f, p_lo, p_hi, rel.tol = 1e-7, abs.tol = 1e-11)$value,
             error = function(e) .density_stop("The nested SD integral could not be resolved.", kind = "method"))
  }
  list(density = moment("density"), below = base_below + moment("below"), above = moment("above"), atom = 0)
}

.gl_unit_rule <- function(n) {
  j <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  J[cbind(j, j + 1L)] <- j / sqrt(4 * j^2 - 1)
  rule <- eigen(J + t(J), symmetric = TRUE)
  list(x = (rule$values + 1) / 2, w = rule$vectors[1L, ]^2)
}

.extract_beta_shapes <- function(splits) {
  ok <- vapply(splits, function(sp) {
    law <- sp$law
    law$lower == 0 && law$upper == 1 && (identical(law$distribution, "beta") || identical(law$distribution, "uniform"))
  }, logical(1))
  if (!all(ok)) return(NULL)
  alpha <- vapply(splits, function(sp) {
    if (identical(sp$law$distribution, "uniform")) return(1)
    if (isTRUE(sp$reverse)) sp$law$parameters$beta else sp$law$parameters$alpha
  }, 0)
  beta <- vapply(splits, function(sp) {
    if (identical(sp$law$distribution, "uniform")) return(1)
    if (isTRUE(sp$reverse)) sp$law$parameters$alpha else sp$law$parameters$beta
  }, 0)
  list(alpha = alpha, beta = beta)
}

.reduce_beta_shapes <- function(alpha, beta) {
  changed <- TRUE
  while (changed && length(alpha) > 1L) {
    changed <- FALSE
    n <- length(alpha)
    for (i in seq_len(n)) {
      for (j in seq_len(n)) {
        if (i == j) next
        if (abs(alpha[i] - (alpha[j] + beta[j])) <= 1e-12 * max(1, alpha[i])) {
          alpha[i] <- alpha[j]
          beta[i] <- beta[i] + beta[j]
          alpha <- alpha[-j]
          beta <- beta[-j]
          changed <- TRUE
          break
        }
      }
      if (changed) break
    }
  }
  list(alpha = alpha, beta = beta)
}

.is_iid_beta_one <- function(alpha, beta) {
  length(alpha) >= 2L &&
    all(abs(beta - 1) <= 1e-13) &&
    all(abs(alpha - alpha[1L]) <= 1e-12 * max(1, alpha[1L]))
}

.beta_product_interval_mass <- function(alpha, beta, lo, hi, n = 48L) {
  if (hi <= lo) return(0)
  red <- .reduce_beta_shapes(alpha, beta)
  alpha <- red$alpha
  beta <- red$beta
  if (length(alpha) == 1L) {
    return(stats::pbeta(hi, alpha[1L], beta[1L]) - stats::pbeta(lo, alpha[1L], beta[1L]))
  }
  if (.is_iid_beta_one(alpha, beta)) {
    d <- length(alpha)
    a <- alpha[1L]
    s_hi <- if (lo <= 0) Inf else -log(lo)
    s_lo <- if (hi >= 1) 0 else -log(hi)
    return(stats::pgamma(s_hi, shape = d, rate = a) - stats::pgamma(s_lo, shape = d, rate = a))
  }
  gl <- .gl_unit_rule(n)
  a_min <- min(alpha)
  a_mult <- sum(abs(alpha - a_min) <= 1e-12 * max(1, a_min))
  b_sum <- sum(beta)
  eval_half <- function(a, b, warp_left, warp_right) {
    if (b <= a) return(0)
    if (warp_right && b == 1) {
      # Integrate the upper tail u in [a, 1] directly in s = -log(u) in [0, -log(a)]
      # so nodes near u = 1 never round to 1.0 even for arbitrarily small b_sum.
      s_hi <- -log(a)
      q <- min(64, max(1, 2 / b_sum))
      s <- s_hi * gl$x^q
      log_ds <- log(s_hi) + log(q) + (q - 1) * log(gl$x)
      lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, s, log_scale = TRUE)
      use <- is.finite(lp)
      if (!any(use)) return(0)
      return(sum(exp(lp[use] + log_ds[use]) * gl$w[use]))
    }
    span <- b - a
    if (warp_left) {
      p <- min(32, max(2, (a_mult + 1.5) / a_min))
      u <- a + span * gl$x^p
      log_du <- log(span) + log(p) + (p - 1) * log(gl$x)
    } else {
      u <- a + span * gl$x
      log_du <- rep(log(span), length(gl$x))
    }
    lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, u)
    use <- is.finite(lp)
    if (!any(use)) return(0)
    sum(exp(lp[use] + log_du[use]) * gl$w[use])
  }
  mid <- 0.5 * (lo + hi)
  eval_half(lo, mid, lo == 0, FALSE) + eval_half(mid, hi, FALSE, hi == 1)
}

.beta_product_nodes <- function(alpha, beta, n_half = 48L) {
  if (.is_iid_beta_one(alpha, beta)) {
    d <- length(alpha)
    a <- alpha[1L]
    gl <- .gl_unit_rule(2L * n_half)
    u <- exp(-stats::qgamma(1 - gl$x, shape = d, rate = a))
    return(list(x = u, mass = gl$w))
  }
  a_min <- min(alpha)
  a_mult <- sum(abs(alpha - a_min) <= 1e-12 * max(1, a_min))
  b_sum <- sum(beta)
  p <- min(16, max(2, (a_mult + 1.5) / a_min))
  q <- min(16, max(1, 2 / b_sum))
  build <- function(nh) {
    gl <- .gl_unit_rule(nh)
    u_l <- 0.5 * gl$x^p
    log_du_l <- log(0.5 * p) + (p - 1) * log(gl$x)
    u_r <- 1 - 0.5 * gl$x^q
    log_du_r <- log(0.5 * q) + (q - 1) * log(gl$x)
    u <- c(u_l, u_r)
    log_du <- c(log_du_l, log_du_r)
    w <- c(gl$w, gl$w)
    lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, u)
    mass <- ifelse(is.finite(lp), exp(lp + log_du) * w, 0)
    list(u = u, mass = mass, total = sum(mass))
  }
  res <- build(n_half)
  if (!is.finite(res$total) || res$total <= 0 || abs(res$total - 1) > 1e-4) {
    res <- build(max(128L, 2L * n_half))
  }
  if (!is.finite(res$total) || res$total <= 0 || abs(res$total - 1) > 1e-4) {
    .density_stop("The nested Beta product quadrature failed normalization checks.", kind = "method")
  }
  list(x = res$u, mass = res$mass / res$total)
}

# Exact 1D C++20 log-Beta convolution for arbitrary Beta/Uniform allocation depth
# (including single-split and reduced multi-split allocations).
.beta_product_probability <- function(state, shapes, at) {
  parts <- Filter(Negate(is.null), c(list(state$split, state$secondary), state$additional))
  if (at < 0) return(list(density = 0, below = 0, above = 1, atom = 0))
  fixed <- state$slope == 0
  if (at == 0) {
    d0 <- if (length(parts) == 1L) .split_zero_density(state, 1L) else .multi_split_zero_density(state, 1L)
    return(list(density = d0, below = 0, above = 1, atom = 0))
  }
  red <- .reduce_beta_shapes(shapes$alpha, shapes$beta)
  alpha <- red$alpha
  beta <- red$beta
  if (fixed) {
    k <- state$shift
    if (at > k) return(list(density = 0, below = 1, above = 0, atom = 0))
    if (at == k) {
      b_sum <- sum(beta)
      d_hi <- if (b_sum < 1 - 1e-12) Inf else if (b_sum > 1 + 1e-12) 0 else {
        exp(sum(lgamma(alpha + beta) - lgamma(alpha)) + log(2 / k))
      }
      return(list(density = d_hi, below = 1, above = 0, atom = 0))
    }
    u0 <- (at / k)^2
    om_u0 <- ((k - at) * (k + at)) / (k^2)
    lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, u0)
    dens <- if (is.finite(lp)) exp(lp + log(2 * at) - 2 * log(k)) else 0
    if (length(alpha) == 1L) {
      return(list(density = dens,
                  below = stats::pbeta(u0, alpha[1L], beta[1L], lower.tail = TRUE),
                  above = stats::pbeta(om_u0, beta[1L], alpha[1L], lower.tail = TRUE),
                  atom = 0))
    }
    if (.is_iid_beta_one(alpha, beta)) {
      d <- length(alpha)
      a <- alpha[1L]
      s0 <- -log(u0)
      return(list(density = dens,
                  below = stats::pgamma(s0, d, a, lower.tail = FALSE),
                  above = stats::pgamma(s0, d, a, lower.tail = TRUE),
                  atom = 0))
    }
    cdf_ok <- function(old, new, tol) {
      if (any(!is.finite(new))) return(FALSE)
      tot <- sum(new)
      if (!is.finite(tot) || abs(tot - 1) > max(10 * tol, 1e-5)) return(FALSE)
      all(abs(new - old) <= tol * pmax(1e-290, abs(new)))
    }
    c_c <- c(below = .beta_product_interval_mass(alpha, beta, 0, u0, 48L),
             above = .beta_product_interval_mass(alpha, beta, u0, 1, 48L))
    c_f <- c(below = .beta_product_interval_mass(alpha, beta, 0, u0, 96L),
             above = .beta_product_interval_mass(alpha, beta, u0, 1, 96L))
    if (!cdf_ok(c_c, c_f, 1e-6)) {
      c_c <- c_f
      c_f <- c(below = .beta_product_interval_mass(alpha, beta, 0, u0, 192L),
               above = .beta_product_interval_mass(alpha, beta, u0, 1, 192L))
      if (!cdf_ok(c_c, c_f, 1e-5)) {
        .density_stop("A nested prior probability is unstable across resolutions.", kind = "method")
      }
    }
    norm <- sum(c_f)
    return(list(density = dens, below = unname(c_f["below"]) / norm,
                above = unname(c_f["above"]) / norm, atom = 0))
  }

  # Continuous (possibly shifted or negatively scaled) root T = shift + slope * R.
  t_ends <- sort(state$shift + state$slope * c(state$law$lower, state$law$upper))
  t_lo <- t_ends[1L]
  t_hi <- t_ends[2L]
  if (at > t_hi) return(list(density = 0, below = 1, above = 0, atom = 0))
  if (is.finite(t_hi) && at == t_hi) {
    d_hi <- .beta_product_scale_upper_density(state$law, state$slope, state$shift, alpha, beta)
    return(list(density = d_hi, below = 1, above = 0, atom = 0))
  }
  base_p <- BayesTools::bt_law_probability(state$law, at, state$slope, state$shift)
  base_below <- base_p$below
  mass_above_t <- base_p$above
  if (mass_above_t <= 0) return(list(density = 0, below = 1, above = 0, atom = 0))

  law_s <- list(root = state$law, slope = state$slope, shift = state$shift, alpha = alpha, beta = beta)
  d_f <- .beta_product_scale_density_one(law_s, at)

  q_base <- c(1e-6, 1e-4, 1e-2, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1 - 1e-4, 1 - 1e-6)
  t_q_base <- sort(unique(state$shift + state$slope * BayesTools::bt_quantile(state$law, q_base)))
  t_q_base <- t_q_base[is.finite(t_q_base) & t_q_base > t_lo & t_q_base < t_hi]
  asymp_lo <- .root_endpoint_asymptotic(state$law, state$slope, state$shift, "lower")
  asymp_hi <- .root_endpoint_asymptotic(state$law, state$slope, state$shift, "upper")

  eval_cdf <- function(n_half) {
    # When Dirichlet neutrality collapses the product to a single Beta, or
    # repeated Beta(a, 1) collapses -log(U) to Gamma(d, a), integrate BOTH
    # lower and upper tails directly without 1 - below cancellation.
    if (length(alpha) == 1L || .is_iid_beta_one(alpha, beta)) {
      if (mass_above_t >= 1e-6) {
        gl <- .gl_unit_rule(2L * n_half)
        p_grid <- if (state$slope > 0) {
          if (base_below <= 0.5) base_below + mass_above_t * gl$x else 1 - mass_above_t * (1 - gl$x)
        } else {
          mass_above_t * gl$x
        }
        T_val <- state$shift + state$slope * BayesTools::bt_quantile(state$law, p_grid)
        ok <- is.finite(T_val) & T_val > at
        if (!any(ok)) return(c(below = 1, above = 0))
        wt <- mass_above_t * gl$w[ok]
        if (length(alpha) == 1L) {
          u_cut <- (at / T_val[ok])^2
          om_u <- ((T_val[ok] - at) * (T_val[ok] + at)) / (T_val[ok]^2)
          add_below <- sum(stats::pbeta(u_cut, alpha[1L], beta[1L], lower.tail = TRUE) * wt)
          add_above <- sum(stats::pbeta(om_u, beta[1L], alpha[1L], lower.tail = TRUE) * wt)
        } else {
          s_cut <- 2 * (log(T_val[ok]) - log(at))
          add_below <- sum(stats::pgamma(s_cut, shape = length(alpha), rate = alpha[1L], lower.tail = FALSE) * wt)
          add_above <- sum(stats::pgamma(s_cut, shape = length(alpha), rate = alpha[1L], lower.tail = TRUE) * wt)
        }
        return(c(below = base_below + add_below, above = add_above))
      }
      # Extreme upper-tail root regime P(T > at) < 1e-6: integrate P(Y > at)
      # directly in s = 2 * log(T / at) on log-density scale to preserve tiny tails.
      gl <- .gl_unit_rule(2L * n_half)
      s_lo <- if (t_lo > at) 2 * (log(t_lo) - log(at)) else 0
      s_hi <- if (is.finite(t_hi)) 2 * (log(t_hi) - log(at)) else Inf
      finite_cap <- if (is.finite(s_hi)) s_hi else s_lo + 4
      br <- if (is.finite(s_hi)) c(s_lo, 0.5 * (s_lo + s_hi), s_hi) else c(s_lo, s_lo + 0.5, s_lo + 2, finite_cap)
      q_lo <- if (is.finite(asymp_lo$order) && asymp_lo$order < 1) min(64, max(2, 2 / asymp_lo$order)) else 2
      q_hi <- if (is.finite(asymp_hi$order) && asymp_hi$order < 1) min(64, max(2, 2 / asymp_hi$order)) else 2
      eval_tail_s <- function(s, ds, dhi = NULL, dlo = NULL) {
        t_val <- at * exp(0.5 * s)
        ok <- is.finite(s) & s > 0 & is.finite(t_val) & t_val >= t_lo & t_val <= t_hi
        if (!any(ok)) return(0)
        lt <- .eval_root_log_density_t(state$law, state$slope, state$shift, t_val[ok],
                                       asymp_hi = asymp_hi, delta_hi = if (!is.null(dhi)) dhi[ok],
                                       asymp_lo = asymp_lo, delta_lo = if (!is.null(dlo)) dlo[ok])
        lp_u <- if (length(alpha) == 1L) {
          stats::pbeta(-expm1(-s[ok]), beta[1L], alpha[1L], lower.tail = TRUE, log.p = TRUE)
        } else {
          stats::pgamma(s[ok], shape = length(alpha), rate = alpha[1L], lower.tail = TRUE, log.p = TRUE)
        }
        val <- log(0.5 * at) + 0.5 * s[ok] + lt + lp_u + log(ds[ok] * gl$w[ok])
        fin <- is.finite(val)
        if (!any(fin)) return(0)
        sum(exp(val[fin]))
      }
      add_above <- 0
      nb <- length(br) - 1L
      for (k in seq_len(nb)) {
        a_p <- br[k]; b_p <- br[k + 1L]; span <- b_p - a_p
        if (span <= 0) next
        if (k == 1L && s_lo > 0) {
          d_s <- span * gl$x^q_lo
          add_above <- add_above + eval_tail_s(a_p + d_s, span * q_lo * gl$x^(q_lo - 1), dlo = t_lo * expm1(0.5 * d_s))
        } else if (k == nb && is.finite(s_hi)) {
          d_s <- span * gl$x^q_hi
          add_above <- add_above + eval_tail_s(b_p - d_s, span * q_hi * gl$x^(q_hi - 1), dhi = t_hi * (-expm1(-0.5 * d_s)))
        } else {
          add_above <- add_above + eval_tail_s(a_p + span * gl$x, rep(span, length(gl$x)))
        }
      }
      if (!is.finite(s_hi)) {
        u <- gl$x
        add_above <- add_above + eval_tail_s(finite_cap + 2 * u / (1 - u), 2 / (1 - u)^2)
      }
      return(c(below = base_below + max(0, mass_above_t - add_above), above = add_above))
    }

    # For general Beta products with bounded or truncated roots T in [T_lo, T_hi],
    # split u in [0, 1] at the exact support-transition knots u1 = (at / T_hi)^2,
    # u2 = (at / T_lo)^2, and mapped root quantiles, integrating the upper tail
    # near u = 1 in s = -log(u) and returning UNNORMALIZED (below, above).
    u1 <- if (is.finite(t_hi) && t_hi > at) min(1, (at / t_hi)^2) else if (is.finite(t_hi) && t_hi <= at) 1 else 0
    u2 <- if (t_lo > at) min(1, (at / t_lo)^2) else 1
    if (u1 >= 1) return(c(below = 1, above = 0))
    bel <- if (u1 > 0) .beta_product_interval_mass(alpha, beta, 0, u1, n_half) else 0
    abv <- if (u2 < 1) .beta_product_interval_mass(alpha, beta, u2, 1, n_half) else 0
    if (u2 > u1) {
      gl <- .gl_unit_rule(n_half)
      a_min <- min(alpha)
      a_mult <- sum(abs(alpha - a_min) <= 1e-12 * max(1, a_min))
      b_sum <- sum(beta)
      u_q <- if (length(t_q_base)) (at / t_q_base[t_q_base > at])^2 else numeric(0)
      u_q <- u_q[is.finite(u_q) & u_q > u1 + 1e-12 & u_q < u2 - 1e-12]
      u_breaks <- sort(unique(c(u1, u_q, u2)))
      if (length(u_breaks) == 2L) u_breaks <- c(u1, 0.5 * (u1 + u2), u2)
      panel_contrib <- function(lo_p, hi_p, warp_l, warp_r) {
        if (hi_p <= lo_p) return(c(0, 0))
        if (warp_r && hi_p == 1) {
          s_hi <- -log(lo_p)
          qw <- min(64, max(1, 2 / b_sum))
          ss <- s_hi * gl$x^qw
          lds <- log(s_hi) + log(qw) + (qw - 1) * log(gl$x)
          lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, ss, log_scale = TRUE)
          use <- is.finite(lp)
          if (!any(use)) return(c(0, 0))
          wt <- exp(lp[use] + lds[use]) * gl$w[use]
          t_arg <- at * exp(0.5 * ss[use])
          p_res <- BayesTools::bt_law_probability(state$law, t_arg, state$slope, state$shift)
          return(c(sum(wt * p_res$below), sum(wt * p_res$above)))
        }
        sp_w <- hi_p - lo_p
        if (warp_l) {
          pw <- min(32, max(2, (a_mult + 1.5) / a_min))
          uu <- lo_p + sp_w * gl$x^pw
          ldu <- log(sp_w) + log(pw) + (pw - 1) * log(gl$x)
        } else {
          uu <- lo_p + sp_w * gl$x
          ldu <- rep(log(sp_w), length(gl$x))
        }
        lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, uu)
        use <- is.finite(lp)
        if (!any(use)) return(c(0, 0))
        wt <- exp(lp[use] + ldu[use]) * gl$w[use]
        p_res <- BayesTools::bt_law_probability(state$law, at / sqrt(uu[use]), state$slope, state$shift)
        c(sum(wt * p_res$below), sum(wt * p_res$above))
      }
      nb <- length(u_breaks) - 1L
      for (k in seq_len(nb)) {
        pk <- panel_contrib(u_breaks[k], u_breaks[k + 1L], k == 1L && u1 == 0, k == nb && u2 == 1)
        bel <- bel + pk[1L]
        abv <- abv + pk[2L]
      }
    }
    c(below = bel, above = abv)
  }

  cdf_ok <- function(old, new, tol) {
    if (any(!is.finite(new))) return(FALSE)
    tot <- sum(new)
    if (!is.finite(tot) || abs(tot - 1) > max(10 * tol, 1e-5)) return(FALSE)
    all(abs(new - old) <= tol * pmax(1e-290, abs(new)))
  }
  c_c <- eval_cdf(48L); c_f <- eval_cdf(96L)
  if (!cdf_ok(c_c, c_f, 1e-6)) {
    c_c <- c_f; c_f <- eval_cdf(192L)
    if (!cdf_ok(c_c, c_f, 1e-5)) {
      .density_stop("A nested prior probability failed convergence or mass-conservation checks.", kind = "method")
    }
  }
  tot_f <- sum(c_f)
  list(density = d_f, below = unname(c_f["below"]) / tot_f,
       above = unname(c_f["above"]) / tot_f, atom = 0)
}

# Exact 1D C++20 log-Beta convolution for arbitrary nested allocation depth.
.deep_probability <- function(state, at) {
  parts <- c(list(state$split, state$secondary), state$additional)
  count <- length(parts)
  if (at < 0) return(list(density = 0, below = 0, above = 1, atom = 0))
  fixed <- state$slope == 0
  if (at == 0) {
    return(list(density = .multi_split_zero_density(state, 1L), below = 0, above = 1, atom = 0))
  }
  shapes <- .extract_beta_shapes(parts)
  if (!is.null(shapes)) {
    return(.beta_product_probability(state, shapes, at))
  }

  # Fallback for truncated or non-Beta splits (up to 4 dimensions).
  if (fixed && at / state$shift >= 1) return(list(density = 0, below = 1, above = 0, atom = 0))
  dimension <- count - as.integer(fixed)
  if (dimension > 4L) .density_stop("The nested region needs more than four numerical dimensions.", kind = "method")
  compute <- function(n) {
    gl <- .gl_unit_rule(n)
    u <- gl$x
    mass <- 6 * u * (1 - u) * gl$w
    product <- weight <- 1
    for (i in seq_len(dimension)) {
      q_p <- u^2 * (3 - 2 * u)
      x <- if (isTRUE(parts[[i]]$reverse)) 1 - BayesTools::bt_quantile(parts[[i]]$law, 1 - q_p) else {
        BayesTools::bt_quantile(parts[[i]]$law, q_p)
      }
      product <- as.vector(outer(product, x))
      weight <- as.vector(outer(weight, mass))
    }
    if (!fixed && count == 2L) {
      rt <- sqrt(product)
      p <- BayesTools::bt_law_probability(state$law, at / rt, state$slope, state$shift)
      return(c(below = sum(weight * p$below), above = sum(weight * p$above),
               density = sum(weight * p$density / rt)))
    }
    if (fixed) {
      val <- (at / state$shift)^2 / product
      p_bel <- if (isTRUE(parts[[count]]$reverse)) {
        1 - BayesTools::bt_cdf(parts[[count]]$law, 1 - val)
      } else {
        BayesTools::bt_cdf(parts[[count]]$law, val)
      }
      return(c(below = sum(weight * p_bel), above = sum(weight * (1 - p_bel))))
    }
    p <- BayesTools::bt_law_probability(state$law, at / sqrt(product), state$slope, state$shift)
    c(below = sum(weight * p$below), above = sum(weight * p$above))
  }
  n <- if (dimension == 4L) 24L else 48L
  coarse <- compute(n)
  fine <- compute(2L * n)
  resolved <- function(x, y) all(is.finite(y) & abs(y - x) <= 1e-6 * pmax(1, abs(y)))
  if (!resolved(coarse, fine) && dimension <= 2L) {
    coarse <- fine
    fine <- compute(4L * n)
  }
  if (!resolved(coarse, fine)) {
    .density_stop("A nested prior probability is unstable across resolutions.", kind = "method")
  }
  list(density = unname(fine["density"]), below = unname(fine["below"]), above = unname(fine["above"]), atom = 0)
}

# Names on the within-block split are distinct from the label of the
# random formula. Resolve the parent's total before its children.
.component_fields <- function(a) {
  result <- list()
  keys <- names(a$mv$blocks)
  for (j in seq_along(a$mv$components)) {
    plan <- a$mv$components[[j]]
    if (is.null(plan$allocation_name)) next
    prefix <- paste0(plan$allocation_name, ": ")
    for (sd in c("tau", "tau2")) {
      field <- paste0(sd, if (.mean_variance_anchor(a, j)) "_common" else "")
      result[[paste0(prefix, sd, "_total")]] <- list(key = keys[j], index = j, field = field)
    }
    for (field in paste0("tau2_prop(", .sd_labels(plan), ")")) {
      result[[paste0(prefix, field)]] <- list(key = keys[j], index = j, field = field)
    }
  }
  result
}

# Resolve aliases within one declared covariance block before mapping the
# local primitive IDs to fitted draw columns. Equal labels in two blocks
# never imply equal random effects.
.correlation_aliases <- function(plan) {
  if (length(plan$units)) return(.exchangeable_labels(plan))
  if (!is.null(plan$cor_id)) {
    labels <- c(plan$cor_label, "rho")
    if (plan$type %in% c("cs", "hcs")) {
      pairs <- which(lower.tri(diag(length(plan$labels))), arr.ind = TRUE)
      labels <- c(labels, paste0("rho(", plan$labels[pairs[, 2L]], ",", plan$labels[pairs[, 1L]], ")"))
    }
    return(unique(labels))
  }
  names(.cpc_labels(plan))
}

.block_correlation <- function(a, block, standardized) {
  plan <- a$mv$components[[block$index]]
  if (!block$field %in% .correlation_aliases(plan)) .invalid("No such correlation in the named random block.")
  ids <- a$mv$component_plan$ids[[block$index]]
  name <- paste0(block$key, ": ", block$field)
  if (length(plan$units)) return(.unit_target(a,plan,block$field,name,standardized,block$index))
  rows <- if (!is.null(a$draws)) {
    root <- if (is.null(a$component_scale)) "tau" else {
      a$component_scale$roots[[a$component_scale$block_root[block$index]]]$id
    }
    gate <- if (length(a$mv$gate_paths)) a$mv$gate_paths[[block$key]] else a$mv$switches[block$key]
    gate <- gate[!is.na(gate)]
    enabled <- if (length(gate)) rowSums(a$events[, gate, drop = FALSE]) == length(gate) else TRUE
    enabled & a$events[, root] & (a$priors[[root]]$upper > 0)
  }
  context <- list(mv = list(structure = plan), priors = plan$laws)
  rotated <- .rotated_correlation(context, block$field, standardized)
  if (!is.null(rotated)) {
    s <- rotated$cases[[1L]]
    s$id <- unname(ids[s$id])
    s$rotation$id <- ids[[s$rotation$id]]
    if (!is.null(s$allocation)) s$allocation$id <- s$id
    s$rows <- rows
  } else if (!is.null(plan$cor_id)) {
    id <- ids[[plan$cor_id]]
    s <- .scalar_case(id, a$priors[[id]], rows, 1)
  } else {
    context$draws <- if (!is.null(a$draws)) .mv_block_draws(a, a$draws, block$index)
    if (is.null(context$draws)) .density_stop("Conditional correlations need fitted draws.", kind = "method")
    s <- .cpc_target(context, block$field, standardized, rows)$cases[[1L]]
    s$id <- ids[[s$id]]
  }
  list(weights = setNames(1, name), gate = name, term = name, component = "random",
       cases = list(s), power = 1L, offset = 0)
}
