# Marginals of a declared Dirichlet are Beta laws. The stick coordinates
# store each concentration and the sum of those remaining after it.
.dirichlet_margin <- function(laws, j) {
  p <- length(laws) + 1L
  if (p == 1L) return(prior("point", list(1)))
  alpha <- c(vapply(laws, function(law) law$parameters$alpha, 0), laws[[p-1L]]$parameters$beta)
  prior("beta", list(alpha[j], sum(alpha[-j])))
}

.product_beta_shapes <- function(law) {
  if (law$lower == 0 && law$upper == 1) {
    if (identical(law$distribution, "beta")) {
      return(list(alpha = law$parameters$alpha, beta = law$parameters$beta))
    }
    if (identical(law$distribution, "uniform")) {
      return(list(alpha = 1, beta = 1))
    }
  }
  if (identical(law$distribution, "product")) {
    l <- .product_beta_shapes(law$left)
    r <- .product_beta_shapes(law$right)
    if (is.null(l) || is.null(r)) return(NULL)
    return(list(alpha = c(l$alpha, r$alpha), beta = c(l$beta, r$beta)))
  }
  NULL
}

# The independent factors of a share
.fraction_factors <- function(share) {
  if (share$distribution == "product") return(c(.fraction_factors(share$left), .fraction_factors(share$right)))
  shapes <- .product_beta_shapes(share)
  if (is.null(shapes)) return(list(share))
  Map(function(alpha, beta) prior("beta", list(alpha, beta)), shapes$alpha, shapes$beta)
}

.allocated_sd <- function(parts, share, multiplier = 1) {
  lapply(parts, function(part) {
    multiplier <- multiplier * part$multiplier
    total <- part$law
    if (share$distribution == "point") {
      if (share$lower == 0) return(.prior_component(prior("point", list(0)), part$mass))
      return(.prior_component(total, part$mass, multiplier * sqrt(share$lower)))
    }
    if (total$distribution == "point") {
      if (total$lower == 0) return(part)
      return(.prior_component(.mapped_prior(share, "sqrt", multiplier * total$lower), part$mass))
    }
    if (inherits(total, "budget_law")) {
      return(.prior_component(BayesTools::bt_total_budget_fraction(total, .fraction_factors(share)), part$mass, multiplier))
    }
    shapes <- .product_beta_shapes(share)
    if (!is.null(shapes)) {
      root_law <- total
      root_slope <- 1
      root_shift <- 0
      if (identical(total$distribution, "mapped") && identical(total$type, "affine")) {
        root_law <- total$law
        root_slope <- total$multiplier
        root_shift <- total$offset
      }
      if (inherits(root_law, "bt_law") && !identical(root_law$distribution, "point")) {
        red <- .reduce_beta_shapes(shapes$alpha, shapes$beta)
        splits_0 <- Map(function(a, b) list(law = prior("beta", list(a, b)), reverse = FALSE), red$alpha, red$beta)
        st_0 <- list(fixed = FALSE, law = root_law, slope = root_slope, shift = root_shift,
                     split = splits_0[[1L]],
                     secondary = if (length(splits_0) >= 2L) splits_0[[2L]] else NULL,
                     additional = if (length(splits_0) > 2L) splits_0[-(1:2)] else list())
        zero_d <- tryCatch(
          if (length(splits_0) == 1L) .split_zero_density(st_0, 1L) else .multi_split_zero_density(st_0, 1L),
          error = function(e) NA_real_
        )
        zero_d2 <- tryCatch(
          if (length(splits_0) == 1L) .split_zero_density(st_0, 2L) else .multi_split_zero_density(st_0, 2L),
          error = function(e) NA_real_
        )
        upper_d <- tryCatch(
          .beta_product_scale_upper_density(root_law, root_slope, root_shift, red$alpha, red$beta),
          error = function(e) NA_real_
        )
        law <- list(
          distribution = "beta_product_scale",
          root = root_law,
          slope = root_slope,
          shift = root_shift,
          alpha = red$alpha,
          beta = red$beta,
          zero_d2 = zero_d2,
          singular = isTRUE(is.infinite(zero_d)),
          singular_upper = isTRUE(is.infinite(upper_d)),
          label = "allocated standard deviation",
          lower = 0,
          upper = max(0, root_shift + root_slope * c(root_law$lower, root_law$upper))
        )
        return(.prior_component(law, part$mass, multiplier))
      }
    }
    nodes <- if (share$distribution == "product") {
      if (share$left$distribution == "product") .unsupported("An SD with more than two nested non-beta splits")
      .cross_nodes(.prior_nodes(share$left), .prior_nodes(share$right), "*")
    } else .prior_nodes(share, 128L)
    nodes$x <- sqrt(nodes$x)
    .prior_component(.scale_curve(total, nodes, "allocated standard deviation"), part$mass, multiplier)
  })
}

# Distinct splits along an allocation path are independent. If the
# concentration of a parent matches the sum of its children's, their
# product reduces to a single Beta by Dirichlet neutrality.
.path_fraction <- function(path) {
  path <- Filter(function(step) step$beta > 0, path)
  if (!length(path)) return(prior("point", list(1)))
  laws <- lapply(path, function(step) prior("beta", list(step$alpha, step$beta)))
  result <- laws[[1L]]
  for (j in seq_along(laws)[-1L]) {
    a <- result$parameters
    b <- laws[[j]]$parameters
    if (result$distribution == "beta" && a$alpha == b$alpha + b$beta) {
      result <- prior("beta", list(b$alpha, a$beta + b$beta))
    } else {
      result <- list(distribution = "product", left = result, right = laws[[j]],
                     label = "nested variance fraction", lower = 0, upper = 1)
    }
  }
  result
}

.fraction_density <- function(law, x) {
  result <- numeric(length(x))
  use <- x > 0 & x < 1
  if (!any(use)) return(result)
  shapes <- .product_beta_shapes(law)
  if (!is.null(shapes)) {
    lp <- BayesTools::bt_beta_product_log_pdf(shapes$alpha, shapes$beta, x[use])
    result[use] <- ifelse(is.finite(lp), exp(lp), 0)
    return(result)
  }
  if (law$left$distribution == "product") .unsupported("A density with more than two nested non-beta splits")
  rule <- .prior_nodes(prior("uniform", list(0, 1)), 128L)
  p <- BayesTools::bt_cdf(law$right, x[use])
  probs <- outer(p, rule$x, function(a, b) a + (1-a)*b)
  values <- BayesTools::bt_quantile(law$right, as.vector(probs))
  ratio <- x[use] / values
  density <- exp(BayesTools::bt_log_density(law$left, ratio)) / values
  result[use] <- (1-p) * as.vector(matrix(density, nrow = sum(use)) %*% rule$mass)
  result
}

.weight_parts <- function(parts, mass) {
  if (mass == 0) return(list())
  lapply(parts, function(part) {
    part$mass <- part$mass * mass
    part
  })
}

# Convert the same branch declarations as hypothesis() and the posterior
# density. The probability of a state and its conditional fraction laws
# must use the same named gates, including the always-active children.
.allocation_prior_cases <- function(a, label, conditional, standardized = FALSE, component = "random") {
  target <- .scalar_target(a, label, standardized, component)
  if (is.null(target)) .unsupported(paste("A marginal prior for", label))
  cases <- .scalar_prior_cases(target, conditional)
  denominator <- sum(vapply(cases, function(s) s$probability, 0))
  parts <- lapply(cases, function(s) {
    mass <- s$probability / denominator
    if (s$fixed) return(.prior_component(prior("point", list(s$shift)), mass))
    if (s$slope == 0) {
      source <- prior("point", list(s$shift))
      factor <- 1
    } else {
      source <- if (s$shift == 0) s$law else .mapped_prior(s$law, "affine", s$slope, s$shift)
      factor <- if (s$shift == 0) s$slope else 1
    }
    splits <- Filter(Negate(is.null), c(list(s$split, s$secondary), s$additional))
    if (!length(splits)) return(.prior_component(source, mass, factor))
    path <- lapply(splits, function(part) {
      fraction <- if (isTRUE(part$reverse)) .complement_fraction(part$law) else part$law
      if (fraction$distribution != "beta") .unsupported("A non-beta fraction of an allocation prior")
      list(alpha = fraction$parameters$alpha, beta = fraction$parameters$beta)
    })
    fraction <- .path_fraction(path)
    .allocated_sd(list(.prior_component(source, mass)), fraction, factor)[[1L]]
  })
  if (target$power == 2L) .square_sd(parts) else parts
}

# For two random axes let u be the first variance fraction and r their
# correlation. A change of basis to (a, b) produces the variance fraction
# q = a^2*u + b^2*(1-u) + 2*a*b*r*sqrt(u*(1-u)), with a^2 + b^2 = 1.
# At fixed q the allowed interval of u has center b^2+(a^2-b^2)*q
# and half-width 2*abs(a*b)*sqrt(q*(1-q)). Integrating on that interval
# avoids resolving a narrow density peak on the original correlation grid.
.direction_density <- function(law, x) {
  inside <- x > 0 & x < 1
  result <- numeric(length(x))
  if (!any(inside)) return(result)
  q <- x[inside]
  h <- sqrt(q * (1-q))
  share <- law$share
  cor <- law$correlation
  cross <- 2*law$a*law$b
  delta <- law$a^2 - law$b^2
  if (cor$distribution == "point") {
    slope <- cross * cor$lower
    if (slope == 0) {
      if (delta == 0) .invalid("A constant rotated variance has no density.")
      result[inside] <- .prior_pdf(share, (q - law$b^2) / delta) / abs(delta)
      return(result)
    }
    value <- 2*q - 1
    norm <- delta^2 + slope^2
    roots <- norm - value^2
    out <- numeric(length(q))
    for (sign in c(-1,1)) {
      ok <- roots > 0
      u <- numeric(length(q))
      u[ok] <- (delta * value[ok] + sign * slope * sqrt(roots[ok])) / norm
      ok <- ok & abs(u) < 1 & (value - delta * u) * slope >= 0
      z <- u[ok]
      derivative <- delta - slope * z / sqrt(1 - z^2)
      out[ok] <- out[ok] + .prior_pdf(share, (z+1)/2) / abs(derivative)
    }
    result[inside] <- out
    return(result)
  }
  if (.uniform_direction(law)) {
    # Under a uniform share and correlation the integral is an arc length.
    angle <- atan2(abs(cross), abs(delta))
    result[inside] <- pmin(angle, acos(abs(2*q-1))) / abs(cross)
    return(result)
  }
  nodes <- .prior_nodes(prior("uniform", list(0,1)), 96L)
  u <- as.numeric(law$b^2 + delta*q + outer(abs(cross)*h, 2*nodes$x-1))
  v <- sqrt(u * (1-u))
  if (any(!is.finite(v) | v <= 0)) .unsupported("A numerically unresolved rotation of random axes")
  # Expanded numerator eliminates subtraction of nearly coincident slopes.
  r <- as.numeric(cross*(q-.5) - outer(sign(cross)*delta*h, 2*nodes$x-1)) / v
  density <- .prior_pdf(share, u) * .prior_pdf(cor, r) * (2*h/v)
  result[inside] <- drop(matrix(density, nrow = length(q)) %*% nodes$mass)
  result
}

.uniform_direction <- function(law) {
  law$share$parameters$alpha == 1 && law$share$parameters$beta == 1 &&
    law$correlation$distribution == "uniform" && law$correlation$lower == -1 && law$correlation$upper == 1
}

.direction_nodes <- function(law, n) {
  a <- law$a
  b <- law$b
  if (.uniform_direction(law)) {
    # Under a uniform share and correlation, the two edges of the law
    # become smooth after substituting q = sin(theta / 2)^2.
    cross <- abs(2*a*b)
    angle <- atan2(cross, abs(a^2 - b^2))
    rule <- .prior_nodes(prior("uniform", list(0,1)), 64L)
    theta <- angle * rule$x
    x <- sin(theta / 2)^2
    mass <- rule$mass * theta * sin(theta) * (angle / (2*cross))
    width <- abs(a^2 - b^2)
    if (width == 0) return(list(x = c(x, 1-x), mass = rep(mass, 2)))
    middle <- sin(angle / 2)^2 + width * rule$x
    list(x = c(x, middle, 1-x), mass = c(mass, rule$mass * width * angle / cross, mass))
  } else {
    correlation <- law$correlation
    r <- if (correlation$distribution == "mapped") {
      nodes <- .prior_nodes(correlation$law, n)
      nodes$x <- correlation$offset + correlation$multiplier * nodes$x
      nodes
    } else .prior_nodes(correlation, n)
    .cross_nodes(.prior_nodes(law$share, n), r, function(u, rho) {
      # A sum of squares respects positive semidefiniteness near cancellation.
      (a*sqrt(u) + b*sqrt(1-u)*rho)^2 + b^2*(1-u)*(1-rho^2)
    })
  }
}

.axis_correlation <- function(plan) {
  if (plan$type == "diag") return(prior("point", list(0)))
  if (!is.null(plan$cor_id)) return(plan$laws[[plan$cor_id]])
  .mapped_prior(plan$laws$cpc2x1, "affine", 2, -1)
}

.constant_rotation <- function(plan, row) {
  if (length(row) != 2L || !all(row != 0) || abs(row[1L]) != abs(row[2L]) ||
      !plan$type %in% c("diag", "us")) return(FALSE)
  rho <- .axis_correlation(plan)
  rho$distribution == "point" && rho$lower == 0
}

.shifted_axis <- function(plan, row, total, path = list()) {
  if (length(row) != 2L || !all(row != 0) || !plan$type %in% c("diag", "us")) {
    .unsupported("An original random SD mixing more than two axes or a constrained covariance")
  }
  share <- plan$laws$share1
  if (is.null(share)) .unsupported("A transformed SD without an allocation law")
  correlation <- .axis_correlation(plan)
  scale <- sqrt(sum(row^2))
  a <- row[1L] / scale
  b <- row[2L] / scale
  multiple <- .allocation_multiplier(plan)
  factor <- scale * sqrt(multiple * prod(vapply(path, function(step) step$multiplier, 0)))
  fraction <- .path_fraction(path)
  if (.constant_rotation(plan, row)) {
    return(.allocated_sd(total, fraction, factor / sqrt(2)))
  }
  direction <- list(distribution = "direction", share = share, correlation = correlation,
                    a = a, b = b, lower = 0, upper = 1, label = "projected variance fraction")
  # A continuous root law provides the smoothing variable. For a fixed
  # root, use the outer block split or the exact direction law instead.
  q <- .direction_nodes(direction, if (fraction$distribution == "point") 72L else 24L)
  lapply(total, function(part) {
    base <- part$law
    weight <- part$multiplier * factor
    if (base$distribution == "point") {
      if (base$lower == 0) return(part)
      value <- if (fraction$distribution == "point") direction else {
        if (fraction$distribution == "product") .unsupported("A fixed shifted SD with two allocation parents")
        .scale_curve(fraction, q, "projected block variance")
      }
      return(.prior_component(.mapped_prior(value, "sqrt"), part$mass, weight * base$lower))
    }
    if (fraction$distribution == "product") .unsupported("A shifted SD with two allocation parents")
    nodes <- .cross_nodes(q, .prior_nodes(fraction, 48L), function(v, s) sqrt(v*s))
    .prior_component(.scale_curve(base, nodes, "original-unit random SD"), part$mass, weight)
  })
}

# A split has no prior conditional on a heterogeneity that no model has.
.require_heterogeneity <- function(a, conditional) {
  if (conditional && !isFALSE(a$averaged) && .heterogeneity_absent(a)) {
    .density_stop("The requested scalar has no eligible prior state.", kind = "method")
  }
}

# The coefficient and the enclosing block use independent allocation
# coordinates. Form their joint multiplier before integrating the root
# SD law, so each gate and each split enters the display exactly once.
.block_prior <- function(a, block, standardized, conditional) {
  j <- block$index
  plan <- a$mv$components[[j]]
  if (is.null(plan) || length(plan$axis_ids)) return(NULL)
  field <- block$field
  if (startsWith(field, "rho(") || startsWith(field,"rho_total(") || field == "rho") {
    return(.correlation_prior(plan, field, standardized))
  }
  variance <- startsWith(field, "tau2(")
  pos <- match(sub("^[^(]+\\((.*)\\)$", "\\1", field), .sd_labels(plan))
  if (is.na(pos)) .invalid("The named random coefficient is absent from this block.")
  p <- length(.sd_labels(plan))
  share <- NULL
  if (.mean_variance_anchor(a, j)) {
    if (!variance && !startsWith(field, "tau(")) .require_heterogeneity(a, conditional)
    share <- .dirichlet_margin(plan$laws[paste0("share", seq_len(p-1L))], pos)
    if (startsWith(field, "tau2_prop(")) return(list(.prior_component(share)))
    size <- .allocation_multiplier(plan)
    if (startsWith(field, "tau2_mult(")) return(list(.prior_component(share, multiplier = size)))
    if (startsWith(field, "tau_mult(")) {
      return(list(.prior_component(.mapped_prior(share, "sqrt", sqrt(size)))))
    }
  }
  if (!variance && !startsWith(field, "tau(")) .invalid("This coefficient has no such allocation.")
  path <- a$mv$component_plan$paths[[j]]
  if (!is.null(share)) {
    path <- c(path, list(list(alpha = share$parameters$alpha, beta = share$parameters$beta, multiplier = size)))
  }
  multiplier <- sqrt(prod(vapply(path, function(step) step$multiplier, 0)))
  mixed <- FALSE
  if (!standardized && !is.null(plan$design)) {
    column <- .sd_column(plan, pos)
    basis <- .random_basis(plan$design)[column, ]
    mixed <- any(basis[-column] != 0)
    if (!mixed) multiplier <- multiplier * abs(basis[column])
  }
  if (!mixed && (is.null(a$component_scale) || .is_allocated(a, j)) && !is.null(.allocation_axis(a))) {
    return(.allocation_prior_cases(a, paste0(block$key, ": ", field), conditional, standardized))
  }
  if (!is.null(a$component_scale)) {
    root <- a$component_scale$roots[[a$component_scale$block_root[j]]]
    total <- .total_scale_prior(a, standardized, conditional, root = root)
  } else total <- .total_scale_prior(a, standardized, conditional)
  parts <- if (mixed) .shifted_axis(plan, basis, total, a$mv$component_plan$paths[[j]]) else
    .allocated_sd(total, .path_fraction(path), multiplier)
  if (variance) parts <- .square_sd(parts)
  if (!conditional && length(a$mv$switches)) {
    gates <- if (length(a$mv$gate_paths)) a$mv$gate_paths[[block$key]] else a$mv$switches[block$key]
    active <- prod(a$model$inclusion[gates[!is.na(gates)]])
    parts <- c(.weight_parts(list(.prior_component(prior("point", list(0)))), 1-active),
               .weight_parts(parts, active))
  }
  parts
}

.square_sd <- function(parts) {
  lapply(parts, function(part) {
    source <- part$law
    if (source$distribution == "mapped" && source$type == "sqrt" && source$offset == 0) {
      return(.prior_component(source$law, part$mass, (part$multiplier * source$multiplier)^2))
    }
    .prior_component(.mapped_prior(source, "square"), part$mass, part$multiplier^2)
  })
}

.correlation_prior <- function(plan, label, standardized) {
  if (length(plan$units)) {
    if (!label %in% .exchangeable_labels(plan)) return(NULL)
    return(list(.prior_component(.unit_prior(plan,label,standardized))))
  }
  # Use a block-local prior specification. Global parameter names can
  # coincide across multiple random slopes.
  p <- length(plan$labels)
  local <- list(mv = list(structure = plan), priors = plan$laws)
  rotation <- .rotated_correlation(local, label, standardized)
  if (!is.null(rotation)) {
    law <- list(distribution = "rotation", label = "original-unit correlation",
                state = rotation$cases[[1L]], lower = -1, upper = 1)
    return(list(.prior_component(law)))
  }
  if (!standardized && plan$type == "us" && !is.null(plan$design)) {
    basis <- .random_basis(plan$design)
    idx <- .cpc_labels(plan)[label]
    mixed_pair <- if (!is.na(idx)) {
      any(vapply(plan$pairs[idx, ], function(j) any(basis[j, -j] != 0), logical(1L)))
    } else {
      any(rowSums(basis != 0) > 1L)
    }
    if (mixed_pair) .unsupported("A correlation involving a shifted random intercept")
  }
  if (!is.null(plan$cor_id) && label %in% c(plan$cor_label, "rho", "correlation")) {
    return(list(.prior_component(plan$laws[[plan$cor_id]])))
  }
  if (plan$type == "us" && p > 1L && is.null(plan$cor_id)) {
    pair <- which(lower.tri(diag(p)), arr.ind = TRUE)
    choices <- paste0("rho(", plan$labels[pair[, 2L]], ",", plan$labels[pair[, 1L]], ")")
    if (label %in% choices || (p == 2L && label == "rho")) {
      law <- .mapped_prior(plan$laws$cpc2x1, "affine", 2, -1)
      return(list(.prior_component(law)))
    }
  }
  NULL
}

# The prior of the total SD, with predictors at the scale intercept. Its
# product with a variance share has no density when the shift is random.
.total_scale_prior <- function(a, standardized, conditional, shared = TRUE, root = NULL) {
  total <- .scale_prior(a, "tau", standardized, conditional, root)
  if (shared && any(vapply(total, function(part) identical(part$law$distribution, "scale_shift"), NA))) {
    .plot_error("The prior of an SD that combines a variance share with scale predictors needs standardized_coefficients = TRUE.",
                "RoBMA_unsupported_plot")
  }
  total
}

.random_prior <- function(a, label, standardized, conditional) {
  if (!is.null(a$budget) && label == "total_heterogeneity") return(if (conditional) list(.prior_component(a$budget$total)) else .total_prior(a))
  if (!is.null(a$budget) && label == "R2") {
    share <- BayesTools::bt_total_budget_share(a$budget)
    p <- if (conditional) 1 else share$weight
    return(c(if (p < 1) list(.prior_component(prior("point", list(0)), 1 - p)), list(.prior_component(share, p))))
  }
  if (!is.null(a$budget$unit_variance) && label != "tau" && grepl("^tau2?($|\\(|_total$|_common$)", label)) {
    return(.allocation_prior_cases(a, label, conditional, standardized))
  }
  plan <- a$mv$structure
  keys <- names(a$mv$blocks)
  if (!is.null(a$component_scale)) {
    if (label %in% names(.allocation_axis(a)$selectors) ||
        !is.null(.component_scale_local_target(a, label, standardized, "random"))) {
      return(.allocation_prior_cases(a, label, conditional, standardized))
    }
    if (!is.null(plan) && (startsWith(label, "rho(") || startsWith(label, "rho_total(") ||
                           label %in% c("rho", "correlation"))) {
      return(.correlation_prior(plan, label, standardized))
    }
    return(NULL)
  }
  if (label %in% c("tau2", "tau2_total", "tau2_common") || startsWith(label, "tau2(")) {
    sd_label <- sub("^tau2", "tau", label)
    parts <- if (sd_label == "tau") .scale_prior(a, "tau", standardized, conditional) else
      .random_prior(a, sd_label, standardized, conditional)
    if (is.null(parts)) return(NULL)
    return(.square_sd(parts))
  }
  if (a$multilevel && is.null(a$mv) && label %in% c("tau(between)", "tau(within)")) {
    total <- .total_scale_prior(a, standardized, conditional)
    fractions <- .coordinate_prior(a, "rho")
    return(do.call(c, lapply(fractions, function(part) {
      law <- part$law
      if (label == "tau(within)") law <- .complement_fraction(law)
      .weight_parts(.allocated_sd(total, law), part$mass)
    })))
  }
  if (is.null(plan) && !length(keys) && !a$multilevel) return(NULL)
  if (!is.null(plan)) {
    p <- length(.sd_labels(plan))
    if (startsWith(label, "rho(") || startsWith(label,"rho_total(") || label %in% c("rho", "correlation")) {
      return(.correlation_prior(plan, label, standardized))
    }
    if (label == "tau_common" && .mean_variance_anchor(a)) return(.total_scale_prior(a, standardized, conditional, FALSE))
    if (plan$type == "id" && length(unique(plan$design$terms)) == 1L && label == paste0("tau(", unique(plan$design$terms), ")")) {
      total <- .total_scale_prior(a, standardized, conditional, FALSE)
      if (standardized) return(total)
      # all coefficients of the term have one SD, for slopes in the units of their predictor
      basis <- .random_basis(plan$design)[seq_along(plan$labels), , drop = FALSE]
      multiple <- unique(signif(abs(diag(basis)), 12))
      if (length(multiple) == 1L) return(.allocated_sd(total, prior("point", list(1)), multiple))
    }
    for (j in seq_len(p)) {
      target <- paste0("(", .sd_labels(plan)[j], ")")
      if (!label %in% paste0(c("tau", "tau2_prop", "tau2_mult", "tau_mult"), target)) next
      heterogeneous <- .mean_variance_anchor(a)
      if (heterogeneous && !startsWith(label, "tau(")) .require_heterogeneity(a, conditional)
      share <- if (heterogeneous) .dirichlet_margin(plan$laws[paste0("share", seq_len(p-1L))], j) else
        prior("point", list(1))
      dimension <- if (!heterogeneous) 1 else .allocation_multiplier(plan)
      if (label == paste0("tau2_prop", target)) {
        if (!heterogeneous) .invalid("No variance share was allocated to this coefficient.")
        return(list(.prior_component(share)))
      }
      if (label == paste0("tau2_mult", target)) return(list(.prior_component(share, multiplier = dimension)))
      if (label == paste0("tau_mult", target)) {
        return(list(.prior_component(.mapped_prior(share, "sqrt", sqrt(dimension)))))
      }
      total <- .total_scale_prior(a, standardized, conditional, shared = heterogeneous)
      factor <- 1
      if (!standardized && !is.null(plan$design)) {
        column <- .sd_column(plan, j)
        row <- .random_basis(plan$design)[column, ]
        if (sum(row != 0) != 1L) return(.shifted_axis(plan, row, total))
        factor <- abs(row[column])
      }
      return(.allocated_sd(total, share, factor * sqrt(dimension)))
    }
  }
  if (length(keys) == 1L && label == paste0("tau(", keys, ")")) return(.total_scale_prior(a, standardized, conditional, FALSE))
  if (length(keys) < 2L || !is.null(plan)) return(NULL)
  if (!is.null(a$mv$component_plan)) {
    if (!label %in% names(.allocation_axis(a)$selectors)) return(NULL)
    return(.allocation_prior_cases(a, label, conditional, standardized))
  }
  if (length(keys) > 2L) .unsupported("A component allocation without a declared tree")

  # For two independently gated intercepts, split the slab first.
  # On a single active block its share is one, and on neither it is undefined.
  probability <- rep(1, 2L)
  if (length(a$mv$switches)) probability <- a$model$inclusion[unname(a$mv$switches)]
  weights <- c((1-probability[1L])*(1-probability[2L]), probability[1L]*(1-probability[2L]),
               probability[2L]*(1-probability[1L]), prod(probability))
  share_id <- match(label, paste0("tau2_prop(", keys, ")"))
  sd_id <- match(label, paste0("tau(", keys, ")"))
  if (label != "tau_total" && is.na(share_id) && is.na(sd_id)) return(NULL)
  if (!is.na(share_id)) {
    m_tau <- if ("tau" %in% names(a$model$inclusion)) a$model$inclusion[["tau"]] else 1
    if (m_tau * .law_positive_prob(a$priors$tau) + (1 - m_tau) * .law_positive_prob(a$nulls$tau) <= 0) {
      .invalid("No positive heterogeneity state defines the requested variance fraction.")
    }
  }
  total <- if (is.na(share_id)) .total_scale_prior(a, standardized, conditional) else NULL
  zero <- list(.prior_component(prior("point", list(0))))
  one <- list(.prior_component(prior("point", list(1))))
  if (conditional && label == "tau_total" && weights[1L] > 0) weights <- c(0, weights[-1L] / sum(weights[-1L]))
  if (conditional && !is.na(share_id)) weights <- c(0, 0, 0, 1)
  fractions <- .coordinate_prior(a, "rho", conditional && !is.na(share_id))
  parts <- do.call(c, lapply(fractions, function(fraction) {
    shares <- list(.complement_fraction(fraction$law), fraction$law)
    if (label == "tau_total") {
      branches <- c(.weight_parts(zero, weights[1L]),
                    .weight_parts(.allocated_sd(total, shares[[1L]]), weights[2L]),
                    .weight_parts(.allocated_sd(total, shares[[2L]]), weights[3L]),
                    .weight_parts(total, weights[4L]))
    } else if (!is.na(sd_id)) {
      active <- if (conditional) 1 else probability[sd_id]
      branches <- c(.weight_parts(zero, 1-active),
                    .weight_parts(.allocated_sd(total, shares[[sd_id]]), active))
    } else {
      # If the sole open block has a fixed zero share, the normalized
      # quantity is undefined in that state, just as when both gates close.
      positive <- vapply(shares, function(law) law$upper > 0, logical(1))
      available <- weights[2:3] * positive
      branches <- c(.weight_parts(zero, available[3L-share_id]), .weight_parts(one, available[share_id]),
                    .weight_parts(list(.prior_component(shares[[share_id]])), weights[4L]))
    }
    .weight_parts(branches, fraction$mass)
  }))
  if (!length(parts)) .invalid("No gate state defines the requested variance fraction.")
  .weight_parts(parts, 1 / sum(vapply(parts, function(part) part$mass, 0)))
}

.complement_fraction <- function(law) {
  limits <- list(1 - law$upper, 1 - law$lower)
  switch(law$distribution,
    point = prior("point", list(1 - law$lower)),
    beta = prior("beta", list(law$parameters$beta, law$parameters$alpha), limits),
    uniform = prior("uniform", limits),
    normal = prior("normal", list(1-law$parameters$mean, law$parameters$sd), limits),
    .unsupported("A transformed nonstandard allocation prior")
  )
}

# A complete random-block declaration owns physical SDs. Multiplier and
# Dirichlet-share summaries from the automatic allocation do not apply.
.axis_prior_labels <- function(plan, prefix) {
  parameters <- paste0("tau(", .sd_labels(plan), ")")
  if (length(plan$units)) return(paste0(prefix,c(parameters,.exchangeable_labels(plan))))
  if (!is.null(plan$cor_id)) {
    parameters <- c(parameters, plan$cor_label)
  } else if (plan$type == "us" && length(plan$labels) > 1L) {
    pair <- which(lower.tri(diag(length(plan$labels))), arr.ind = TRUE)
    parameters <- c(parameters, paste0("rho(", plan$labels[pair[,2L]], ",", plan$labels[pair[,1L]], ")"))
  }
  paste0(prefix, parameters)
}

.independent_rotation <- function(plan, row, laws, iid_half_normal, variance) {
  if (length(row) != 2L || !plan$type %in% c("diag", "us")) {
    .unsupported("A shift across more than two independent coefficient scales")
  }
  rho <- .axis_correlation(plan)
  if (all(vapply(laws, function(law) law$distribution == "point", logical(1)))) {
    sd <- vapply(laws, function(law) law$lower, 0) * row
    intercept <- sum(sd^2)
    slope <- 2 * prod(sd)
    projected <- if (slope == 0) prior("point", list(intercept)) else
      .mapped_prior(rho, "affine", slope, intercept)
  } else if (iid_half_normal) {
    # Sum of two equal-scale half-normal squares is independent of their
    # beta(1/2,1/2) fraction. Condition on that fraction and the correlation.
    size <- sqrt(sum(row^2))
    direction <- list(a = row[1L]/size, b = row[2L]/size, correlation = rho,
                      share = prior("beta", list(.5,.5)))
    nodes <- .direction_nodes(direction, 80L)
    nodes$x <- nodes$x * size^2
    total <- prior("gamma", list(1, .5 / laws[[1L]]$parameters$sd^2))
    projected <- .scale_curve(total, nodes, "original-unit random variance")
  } else .unsupported("An original random SD mixing distinct independent scale laws")
  if (variance) projected else .mapped_prior(projected, "sqrt")
}

.axis_prior <- function(a, parameter, standardized) {
  blocks <- names(a$mv$blocks)
  requested <- sub("^\\(mu\\) ", "", parameter)
  for (j in seq_along(blocks)) {
    plan <- .effect_plan(a, j)
    if (!length(plan$axis_ids)) next
    prefix <- paste0(blocks[j], ": ")
    label <- if (startsWith(requested, prefix)) substring(requested, nchar(prefix) + 1L) else requested
    if (length(blocks) > 1L && identical(label, requested) && !label %in%
        c(paste0("tau(", blocks[j], ")"), paste0("tau2(", blocks[j], ")"), plan$axis_ids)) next
    axis <- plan$axis_ids
    laws <- plan$laws[axis]
    answer <- function(law, multiplier = 1, square = FALSE) {
      mixture <- inherits(law, "bt_mixture")
      parts <- Map(.prior_component, if (mixture) law$laws else list(law), if (mixture) law$probability else 1, multiplier)
      setNames(list(if (square) .square_sd(parts) else parts), requested)
    }
    if (label %in% axis) return(answer(laws[[label]]))
    if (startsWith(label, "tau2_prop(") || startsWith(label, "tau_mult(") || startsWith(label, "tau2_mult(")) {
      index <- match(sub("^[^(]+\\((.*)\\)$", "\\1", label), .sd_labels(plan))
      if (is.na(index)) .invalid("Unknown random-effect coefficient.")
      # A share is a derived coordinate even when the model draws
      # independent SDs. Its law need not be a declared allocation prior.
      split <- .independent_share(a, plan, index)
      if (is.null(split)) .unsupported("A normalized share of these independent SD laws")
      if (startsWith(label, "tau2_prop(")) return(answer(split$law))
      dimension <- .allocation_multiplier(plan)
      if (startsWith(label, "tau2_mult(")) return(answer(split$law, dimension))
      return(answer(.mapped_prior(split$law, "sqrt", sqrt(dimension))))
    }
    variance <- startsWith(label, "tau2")
    key <- sub("^tau2", "tau", label)
    normal <- function(law) law$distribution == "normal" && law$parameters$mean == 0 &&
      law$lower == 0 && law$upper == Inf
    iid_half_normal <- normal(laws[[1L]]) && all(vapply(laws, identical, logical(1), laws[[1L]]))
    own <- if (identical(label, requested) && !.names_coefficient(a, key)) paste0("tau(", blocks[j], ")")
    if (key %in% c("tau", "tau_common", "exp(intercept)", own)) {
      if (all(vapply(laws, function(law) law$distribution == "point", logical(1)))) {
        v <- mean(vapply(laws, function(law) law$lower^2, 0))
        return(answer(prior("point", list(if (variance) v else sqrt(v)))))
      }
      if (!iid_half_normal) .unsupported("A derived RMS from these independent coefficient SDs")
      shape <- length(axis) / 2
      v <- prior("gamma", list(shape, shape / laws[[1L]]$parameters$sd^2))
      return(answer(if (variance) v else .mapped_prior(v, "sqrt")))
    }
    position <- match(key, paste0("tau(", .sd_labels(plan), ")"))
    if (!is.na(position)) {
      law <- laws[[position]]
      factor <- 1
      if (!standardized && !is.null(plan$design)) {
        column <- .sd_column(plan, position)
        row <- .random_basis(plan$design)[column, ]
        if (sum(row != 0) != 1L) return(answer(.independent_rotation(plan, row, laws, iid_half_normal, variance)))
        factor <- abs(row[column])
      }
      return(answer(law, factor, square = variance))
    }
    if (label %in% .exchangeable_labels(plan)) return(answer(.unit_prior(plan,label,standardized)))
    if (!startsWith(label, "rho(") && !label %in% c("rho", "correlation")) next
    if (!standardized && plan$type == "us" && !is.null(plan$design) &&
        any(rowSums(.random_basis(plan$design) != 0) > 1L)) {
      if (!iid_half_normal) .unsupported("A correlation involving a shifted random intercept and non-Gaussian SDs")
      # Squared independent half-normals give Beta(1/2,1/2) for the share.
      data <- list(mv = list(structure = plan), priors = c(plan$laws, list(share1 = prior("beta", list(.5,.5)))))
      rotation <- .rotated_correlation(data, label, FALSE)
      if (is.null(rotation)) .unsupported("A rotation involving multiple random slopes")
      return(answer(list(distribution = "rotation", label = "original-unit correlation",
                         state = rotation$cases[[1L]], lower = -1, upper = 1)))
    }
    if (!is.null(plan$cor_id) && label %in% c("rho", "correlation", plan$cor_label)) {
      return(answer(plan$laws[[plan$cor_id]]))
    }
    if (plan$type == "us" && is.null(plan$cor_id) &&
        (label %in% .axis_prior_labels(plan, "") || (length(axis) == 2L && label == "rho"))) {
      return(answer(.mapped_prior(plan$laws$cpc2x1, "affine", 2, -1)))
    }
  }
  NULL
}
