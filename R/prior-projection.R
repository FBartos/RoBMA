# Every reported law is a mixture of scaled scalar components. An exact
# point is always separate from the continuous density of the same term.
.prior_component <- function(law, mass = 1, multiplier = 1) {
  list(law = law, mass = unname(mass), multiplier = unname(multiplier))
}

.coordinate_prior <- function(a, key, conditional = FALSE, multiplier = 1) {
  alt <- a$priors[[key]]
  null <- a$nulls[[key]]
  if (!inherits(alt, "bt_law")) .invalid(paste("Unknown prior coordinate", key))
  expand <- function(law, mass) {
    lapply(BayesTools::bt_components(list(law)),function(part)
      .prior_component(part$laws[[1L]], mass * part$probability, multiplier))
  }
  if (is.null(null) || conditional) return(expand(alt,1))
  probability <- a$model$inclusion[[a$model$groups[[key]]]]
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

.beta_product_scale_density <- function(law, x) {
  root <- law$root
  slope <- law$slope
  shift <- law$shift
  alpha <- law$alpha
  beta <- law$beta
  b_sum <- sum(beta)
  q_warp <- min(16, max(1, 2 / b_sum))
  gl <- .gl_unit_rule(64L)
  gl_fine <- .gl_unit_rule(128L)
  eval_one <- function(at) {
    if (!is.finite(at) || at < 0) return(0)
    if (at == 0) {
      splits <- Map(function(a, b) list(law = prior("beta", list(a, b)), reverse = FALSE), alpha, beta)
      state <- list(fixed = FALSE, law = root, slope = slope, shift = shift,
                    split = splits[[1L]],
                    secondary = if (length(splits) >= 2L) splits[[2L]] else NULL,
                    additional = if (length(splits) > 2L) splits[-(1:2)] else list())
      val <- if (length(splits) == 1L) .split_zero_density(state, 1L) else .multi_split_zero_density(state, 1L)
      return(if (is.finite(val)) val else 0)
    }
    r_cut <- (at - shift) / slope
    if (slope > 0) {
      p_lo <- BayesTools::bt_cdf(root, r_cut)
      p_hi <- 1
    } else {
      p_lo <- 0
      p_hi <- BayesTools::bt_cdf(root, r_cut)
    }
    if (p_hi <= p_lo) return(0)
    span <- p_hi - p_lo
    run_rule <- function(rule) {
      p_grid <- if (slope > 0) p_lo + span * rule$x^q_warp else p_hi - span * rule$x^q_warp
      jac_p <- span * q_warp * rule$x^(q_warp - 1)
      T_val <- shift + slope * BayesTools::bt_quantile(root, p_grid)
      ok <- is.finite(T_val) & T_val > at
      if (!any(ok)) return(0)
      u_val <- (at / T_val[ok])^2
      lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, u_val)
      use <- is.finite(lp)
      if (!any(use)) return(0)
      sum(exp(lp[use] + log(2 * at) - 2 * log(T_val[ok][use])) * jac_p[ok][use] * rule$w[ok][use])
    }
    d1 <- run_rule(gl)
    d2 <- run_rule(gl_fine)
    if (is.finite(d2) && abs(d2 - d1) <= 1e-5 * max(1, abs(d2))) return(d2)
    run_rule(.gl_unit_rule(256L))
  }
  vapply(x, eval_one, numeric(1))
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

.curve_range <- function(law) {
  if (law$distribution == "beta_product_scale") return(.beta_product_scale_range(law))
  if (law$distribution == "direction") return(c(.001, .999))
  if (law$distribution == "rotation") return(c(-.999, .999))
  if (law$distribution == "product") return(c(.001, .999))
  if (law$distribution == "mapped") {
    limits <- .curve_range(law$law)
    if (law$type %in% c("log", "square") && limits[1L] == 0) {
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
  limits <- BayesTools::bt_quantile(law, c(.001, .999))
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

.project_ordered <- function(plan, unit, weights) {
  law <- unit$law$total
  w <- numeric(length(unit$ids))
  w[match(names(weights), unit$ids)] <- weights
  if (all(w == w[1L])) return(.prior_component(law, multiplier = w[1L]))
  if (!is.null(unit$fixed)) {
    value <- sum(w * unit$fixed)
    if (value == 0) return(.prior_component(prior("point", list(0))))
    return(.prior_component(law, multiplier = value))
  }
  multiple <- unique(w[w != 0])
  if (length(multiple) != 1L) .unsupported("A weighted contrast over distinct Dirichlet increments")
  # The sum of any subset of Dirichlet shares is Beta distributed.
  alpha <- plan$allocations[[unit$split]]$alpha
  a <- sum(alpha[w != 0])
  b <- sum(alpha[w == 0])
  fraction <- prior("beta", list(a, b))
  if (law$distribution == "point") {
    if (law$lower == 0) return(.prior_component(law))
    return(.prior_component(fraction, multiplier = multiple * law$lower))
  }
  singular <- a <= 1 && BayesTools::bt_log_density(law, 0) > -Inf
  product <- .scale_curve(law, .prior_nodes(fraction, 128L), "ordered level", singular)
  .prior_component(product, multiplier = multiple)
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
    joint <- function(laws) vapply(laws[ids], inherits, logical(1), "structured_law")
    structured <- joint(a$priors) | (!conditional & joint(a$nulls))
    if (any(structured)) {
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
            .project_ordered(a$model$structured, units[[1L]], active)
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
    if (length(active) == 1L) {
      return(.coordinate_prior(a, names(active), conditional, active[[1L]]))
    }
    law <- BayesTools::bt_linear_law(a$model, active, conditional = conditional, event = event)
    lapply(seq_len(nrow(law)), function(j) {
      component <- if (law$sd[j] == 0) prior("point", list(law$mean[j])) else
        prior("normal", list(law$mean[j], law$sd[j]))
      .prior_component(component, law$probability[j])
    })
  })
  setNames(result, rownames(W))
}

# A monotone one-dimensional map has an analytic Jacobian. Keep these
# descriptors local to display preparation. Plot records remain data only.
.mapped_prior <- function(law, type, multiplier = 1, offset = 0) {
  forward <- switch(type, sqrt = sqrt, exp = exp, log = log, affine = identity, square = function(v) v^2)
  limits <- offset + multiplier * forward(c(law$lower, law$upper))
  if (law$distribution == "point") return(prior("point", list(limits[1L])))
  list(distribution = "mapped", law = law, type = type, multiplier = multiplier, offset = offset,
       lower = min(limits), upper = max(limits), label = paste(type, "of", .prior_label(law)))
}

.mapped_density <- function(law, x) {
  u <- (x - law$offset) / law$multiplier
  y <- numeric(length(u))
  use <- x >= law$lower & x <= law$upper
  if (law$type == "exp") use <- use & u > 0
  u <- u[use]
  inverse <- switch(law$type, sqrt = u^2, exp = log(u), log = exp(u), square = sqrt(u), affine = u)
  jacobian <- switch(law$type, sqrt = 2*u, exp = 1/u, log = exp(u), square = 1/(2*sqrt(u)), affine = 1)
  y[use] <- .prior_pdf(law$law, inverse) * jacobian / abs(law$multiplier)
  y
}

.prior_pdf <- function(law, x) {
  switch(law$distribution, integrated = .integrated_values(law, x, TRUE),
         beta_product_scale = .beta_product_scale_density(law, x),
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
  terms <- .coordinate_prior(a, id, conditional)
  slopes <- data.frame(probability = 1, mean = 0, sd = 0)
  if (!standardized && !is.null(d) && length(d$ids) > 1L) {
    basis <- bt_basis(d)[1L, -1L, drop = FALSE]
    weights <- .contrast_row(basis, 1L)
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
    } else {
      nodes <- .prior_nodes(prior("lognormal", list(center, width)), 128L)
      law <- .scale_curve(law, nodes, "original-unit SD intercept")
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
