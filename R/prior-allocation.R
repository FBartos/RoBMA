# Marginals of a declared Dirichlet are Beta laws. The stick coordinates
# store each concentration and the sum of those remaining after it.
.dirichlet_margin <- function(laws, j) {
  p <- length(laws) + 1L
  if (p == 1L) return(prior("point", list(1)))
  alpha <- c(vapply(laws, function(law) law$parameters$alpha, 0), laws[[p-1L]]$parameters$beta)
  prior("beta", list(alpha[j], sum(alpha[-j])))
}

.allocated_sd <- function(parts, share, multiplier = 1) {
  lapply(parts, function(part) {
    total <- part$law
    if (share$distribution == "point") {
      if (share$lower == 0) return(.prior_component(prior("point", list(0)), part$mass))
      return(.prior_component(total, part$mass, multiplier * sqrt(share$lower)))
    }
    if (total$distribution == "point") {
      if (total$lower == 0) return(part)
      return(.prior_component(.mapped_prior(share, "sqrt", multiplier * total$lower), part$mass))
    }
    nodes <- if (share$distribution == "product") {
      if (share$left$distribution == "product") .unsupported("An SD with more than two nested beta splits")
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
  if (law$left$distribution == "product") .unsupported("A density with more than two nested beta splits")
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

.tree_prior <- function(a, target, total, conditional) {
  paths <- a$mv$component_plan$paths
  labels <- names(paths)
  sd_id <- match(target, paste0("tau(", labels, ")"))
  fraction_id <- match(target, paste0("tau2_prop(", labels, ")"))
  if (target != "tau_total" && is.na(sd_id) && is.na(fraction_id)) return(NULL)
  zero <- list(.prior_component(prior("point", list(0))))
  multipliers <- vapply(paths, function(path) prod(vapply(path, function(s) s$multiplier, 0)), 0)
  switches <- a$mv$switches
  if (!is.na(sd_id)) {
    fraction <- .path_fraction(paths[[sd_id]])
    parts <- .allocated_sd(total, fraction, sqrt(multipliers[sd_id]))
    active <- if (conditional || !length(switches)) 1 else a$model$inclusion[[switches[[sd_id]]]]
    return(c(.weight_parts(zero, 1-active), .weight_parts(parts, active)))
  }
  if (length(unique(multipliers)) != 1L) .unsupported("A total over differently scaled allocation paths")
  dimension <- multipliers[[1L]]
  if (!length(switches)) {
    if (!is.na(fraction_id)) return(list(.prior_component(.path_fraction(paths[[fraction_id]]))))
    return(lapply(total, function(part) .prior_component(part$law, part$mass, sqrt(dimension))))
  }
  # Whole-branch gates leave the total active mass beta distributed.
  # The relative proportions of the retained branches are independent
  # of that mass, with only the active concentrations in their denominator.
  top <- vapply(paths, function(path) path[[1L]]$index, 0)
  if (any(vapply(split(switches, top), function(ids) length(unique(ids)) != 1L, logical(1)))) {
    .unsupported("Separate gates below a common allocation split")
  }
  first <- !duplicated(top)
  alpha <- vapply(paths[first], function(path) path[[1L]]$alpha, 0)
  gates <- unique(switches)
  if (length(gates) > 12L) .unsupported("Prior display with more than twelve independent switches")
  inclusion <- a$model$inclusion[gates]
  states <- lapply(0:(2^length(gates)-1L), function(state) {
    active <- as.logical(intToBits(state)[seq_along(gates)])
    probability <- prod(ifelse(active, inclusion, 1-inclusion))
    chosen <- active[match(switches, gates)]
    if (!any(chosen)) {
      if (conditional || !is.na(fraction_id)) return(list())
      return(.weight_parts(zero, probability))
    }
    selected <- sum(alpha[chosen[first]])
    if (is.na(fraction_id)) {
      rest <- sum(alpha[!chosen[first]])
      fraction <- if (rest == 0) prior("point", list(1)) else prior("beta", list(selected, rest))
      return(.weight_parts(.allocated_sd(total, fraction, sqrt(dimension)), probability))
    }
    if (conditional && !all(chosen)) return(list())
    if (!chosen[fraction_id]) {
      return(.weight_parts(zero, probability))
    }
    path <- paths[[fraction_id]]
    path[[1L]]$beta <- sum(alpha[chosen[first] & top[first] != top[fraction_id]])
    list(.prior_component(.path_fraction(path), probability))
  })
  parts <- do.call(c, states)
  .weight_parts(parts, 1 / sum(vapply(parts, function(part) part$mass, 0)))
}

# The coefficient and the enclosing block use independent allocation
# coordinates. Form their joint multiplier before integrating the root
# SD law, so each gate and each split enters the display exactly once.
.block_prior <- function(a, block, standardized, conditional) {
  j <- block$index
  plan <- a$mv$components[[j]]
  if (is.null(plan) || length(plan$axis_ids)) return(NULL)
  field <- block$field
  if (startsWith(field, "rho(") || field == "rho") {
    return(.correlation_prior(plan, field, standardized))
  }
  variance <- startsWith(field, "tau2(")
  pos <- match(sub("^[^(]+\\((.*)\\)$", "\\1", field), plan$labels)
  if (is.na(pos)) .invalid("The named random coefficient is absent from this block.")
  p <- length(plan$labels)
  share <- NULL
  if (.mean_variance_anchor(a, j)) {
    share <- .dirichlet_margin(plan$laws[paste0("share", seq_len(p-1L))], pos)
    if (startsWith(field, "tau2_prop(")) return(list(.prior_component(share)))
    if (startsWith(field, "tau2_mult(")) return(list(.prior_component(share, multiplier = p)))
    if (startsWith(field, "tau_mult(")) {
      return(list(.prior_component(.mapped_prior(share, "sqrt", sqrt(p)))))
    }
  }
  if (!variance && !startsWith(field, "tau(")) .invalid("This coefficient has no such allocation.")
  path <- a$mv$component_plan$paths[[j]]
  if (!is.null(share)) {
    path <- c(path, list(list(alpha = share$parameters$alpha, beta = share$parameters$beta, multiplier = p)))
  }
  multiplier <- sqrt(prod(vapply(path, function(step) step$multiplier, 0)))
  if (!standardized && !is.null(plan$design)) {
    basis <- .random_basis(plan$design)[pos, ]
    if (any(basis[-pos] != 0)) .unsupported("A prior for a random SD mixing several centered slopes")
    multiplier <- multiplier * abs(basis[pos])
  }
  if (!is.null(a$scale)) .unsupported("A block RMS prior with a varying scale")
  if (!is.null(a$component_scale)) {
    root <- a$component_scale$roots[[a$component_scale$block_root[j]]]
    if (length(root$ids)) .unsupported("A block RMS prior with a varying component scale")
    total <- .coordinate_prior(a, root$id, conditional)
  } else total <- .coordinate_prior(a, "tau", conditional)
  parts <- .allocated_sd(total, .path_fraction(path), multiplier)
  if (variance) parts <- .square_sd(parts)
  if (!conditional && length(a$mv$switches)) {
    active <- a$model$inclusion[[a$mv$switches[[j]]]]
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
  if (!standardized && plan$type == "us" && !is.null(plan$design) &&
      any(rowSums(.random_basis(plan$design) != 0) > 1L)) {
    .unsupported("A correlation involving a shifted random intercept")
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

.random_prior <- function(a, label, standardized, conditional) {
  plan <- a$mv$structure
  keys <- names(a$mv$blocks)
  if (!is.null(a$component_scale)) return(NULL)
  if (label %in% c("tau2", "tau2_total", "tau2_common") || startsWith(label, "tau2(")) {
    sd_label <- sub("^tau2", "tau", label)
    parts <- if (sd_label == "tau") .scale_prior(a, "tau", standardized, conditional) else
      .random_prior(a, sd_label, standardized, conditional)
    if (is.null(parts)) return(NULL)
    return(.square_sd(parts))
  }
  total <- .coordinate_prior(a, "tau", conditional)
  if (a$multilevel && is.null(a$mv) && label %in% c("tau(between)", "tau(within)")) {
    fractions <- .coordinate_prior(a, "rho")
    return(do.call(c, lapply(fractions, function(part) {
      law <- part$law
      if (label == "tau(within)") law <- .complement_fraction(law)
      .weight_parts(.allocated_sd(total, law), part$mass)
    })))
  }
  if (is.null(plan) && !length(keys) && !a$multilevel) return(NULL)
  if (!is.null(plan)) {
    p <- length(plan$labels)
    if (label == "tau_common" && .mean_variance_anchor(a)) return(total)
    if (startsWith(label, "rho(") || label %in% c("rho", "correlation")) {
      return(.correlation_prior(plan, label, standardized))
    }
    if (plan$type == "id" && length(unique(plan$design$terms)) == 1L &&
        label == paste0("tau(", unique(plan$design$terms), ")")) return(total)
    for (j in seq_len(p)) {
      target <- paste0("(", plan$labels[j], ")")
      if (!label %in% paste0(c("tau", "tau2_prop", "tau2_mult", "tau_mult"), target)) next
      heterogeneous <- .mean_variance_anchor(a)
      share <- if (heterogeneous) .dirichlet_margin(plan$laws[paste0("share", seq_len(p-1L))], j) else
        prior("point", list(1))
      dimension <- if (heterogeneous) p else 1
      if (label == paste0("tau2_prop", target)) {
        if (!heterogeneous) .invalid("No variance share was allocated to this coefficient.")
        return(list(.prior_component(share)))
      }
      if (label == paste0("tau2_mult", target)) return(list(.prior_component(share, multiplier = dimension)))
      if (label == paste0("tau_mult", target)) {
        return(list(.prior_component(.mapped_prior(share, "sqrt", sqrt(dimension)))))
      }
      factor <- 1
      if (!standardized && !is.null(plan$design)) {
        row <- .random_basis(plan$design)[j, ]
        if (sum(row != 0) != 1L) .unsupported("A random intercept mixing several centered slopes")
        factor <- abs(row[j])
      }
      return(.allocated_sd(total, share, factor * sqrt(dimension)))
    }
  }
  if (length(keys) == 1L && label == paste0("tau(", keys, ")")) return(total)
  if (length(keys) < 2L || !is.null(plan)) return(NULL)
  if (!is.null(a$mv$component_plan)) return(.tree_prior(a, label, total, conditional))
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
  parameters <- paste0("tau(", plan$labels, ")")
  if (!is.null(plan$cor_id)) {
    parameters <- c(parameters, plan$cor_label)
  } else if (plan$type == "us" && length(plan$labels) > 1L) {
    pair <- which(lower.tri(diag(length(plan$labels))), arr.ind = TRUE)
    parameters <- c(parameters, paste0("rho(", plan$labels[pair[,2L]], ",", plan$labels[pair[,1L]], ")"))
  }
  paste0(prefix, parameters)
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
    answer <- function(law, multiplier = 1) setNames(list(list(.prior_component(law, multiplier = multiplier))), requested)
    if (label %in% axis) return(answer(laws[[label]]))
    if (startsWith(label, "tau2_prop(") || startsWith(label, "tau_mult(") || startsWith(label, "tau2_mult(")) {
      index <- match(sub("^[^(]+\\((.*)\\)$", "\\1", label), plan$labels)
      if (is.na(index)) .invalid("Unknown random-effect coefficient.")
      # A share is a derived coordinate even when the model draws
      # independent SDs. Its law need not be a declared allocation prior.
      split <- .independent_share(a, plan, index)
      if (is.null(split)) .unsupported("A normalized share of these independent SD laws")
      if (startsWith(label, "tau2_prop(")) return(answer(split$law))
      if (startsWith(label, "tau2_mult(")) return(answer(split$law, length(axis)))
      return(answer(.mapped_prior(split$law, "sqrt", sqrt(length(axis)))))
    }
    variance <- startsWith(label, "tau2")
    key <- sub("^tau2", "tau", label)
    normal <- function(law) law$distribution == "normal" && law$parameters$mean == 0 &&
      law$lower == 0 && law$upper == Inf
    iid_half_normal <- normal(laws[[1L]]) && all(vapply(laws, identical, logical(1), laws[[1L]]))
    if (key %in% c("tau", "tau_common", "exp(intercept)", paste0("tau(", blocks[j], ")"))) {
      if (all(vapply(laws, function(law) law$distribution == "point", logical(1)))) {
        v <- mean(vapply(laws, function(law) law$lower^2, 0))
        return(answer(prior("point", list(if (variance) v else sqrt(v)))))
      }
      if (!iid_half_normal) .unsupported("A derived RMS from these independent coefficient SDs")
      shape <- length(axis) / 2
      v <- prior("gamma", list(shape, shape / laws[[1L]]$parameters$sd^2))
      return(answer(if (variance) v else .mapped_prior(v, "sqrt")))
    }
    position <- match(key, paste0("tau(", plan$labels, ")"))
    if (!is.na(position)) {
      law <- laws[[position]]
      factor <- 1
      if (!standardized && !is.null(plan$design)) {
        row <- .random_basis(plan$design)[position, ]
        if (sum(row != 0) != 1L) .unsupported("An original random SD mixing several independent coefficient scales")
        factor <- abs(row[position])
      }
      if (variance) return(answer(.mapped_prior(law, "square"), factor^2))
      return(answer(law, factor))
    }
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
