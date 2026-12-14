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
    if (!chosen[fraction_id]) {
      if (conditional) return(list())
      return(.weight_parts(zero, probability))
    }
    path <- paths[[fraction_id]]
    path[[1L]]$beta <- sum(alpha[chosen[first] & top[first] != top[fraction_id]])
    list(.prior_component(.path_fraction(path), probability))
  })
  parts <- do.call(c, states)
  .weight_parts(parts, 1 / sum(vapply(parts, function(part) part$mass, 0)))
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
    return(lapply(parts, function(part) {
      .prior_component(.mapped_prior(part$law, "square"), part$mass, part$multiplier^2)
    }))
  }
  total <- .coordinate_prior(a, "tau", conditional)
  if (a$multilevel && is.null(a$mv) && label %in% c("tau(between)", "tau(within)")) {
    fractions <- .coordinate_prior(a, "rho")
    return(do.call(c, lapply(fractions, function(part) {
      law <- part$law
      if (label == "tau(within)") {
        if (law$distribution == "point") law <- prior("point", list(1-law$lower)) else {
          if (law$distribution != "beta") .unsupported("A non-beta within-cluster allocation")
          law <- prior("beta", list(law$parameters$beta, law$parameters$alpha),
                       list(1-law$upper, 1-law$lower))
        }
      }
      .weight_parts(.allocated_sd(total, law), part$mass)
    })))
  }
  if (is.null(plan) && !length(keys) && !a$multilevel) return(NULL)
  if (!is.null(plan)) {
    p <- length(plan$labels)
    if (label == "tau_common" && .mean_variance_anchor(a)) return(total)
    if (startsWith(label, "rho(") || label %in% c("rho", "correlation")) {
      rotation <- .rotated_correlation(a, label, standardized)
      if (!is.null(rotation)) {
        law <- list(distribution = "rotation", label = "original-unit correlation",
                    state = rotation$cases[[1L]], lower = -1, upper = 1)
        return(list(.prior_component(law)))
      }
      if (!standardized && plan$type == "us" && !is.null(plan$design) &&
          any(rowSums(.random_basis(plan$design) != 0) > 1L)) {
        .unsupported("A correlation involving a shifted random intercept")
      }
      if (!is.null(plan$cor_id) && label %in% c(plan$cor_label, "rho")) {
        return(.coordinate_prior(a, plan$cor_id, conditional))
      }
      if (plan$type == "us" && p > 1L && is.null(plan$cor_id)) {
        pair <- which(lower.tri(diag(p)), arr.ind = TRUE)
        choices <- paste0("rho(", plan$labels[pair[, 2L]], ",", plan$labels[pair[, 1L]], ")")
        if (label %in% choices || (p == 2L && label == "rho")) {
          law <- .mapped_prior(plan$laws$cpc2x1, "affine", 2, -1)
          return(list(.prior_component(law)))
        }
      }
      return(NULL)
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
  if (!is.null(a$nulls$rho)) .unsupported("A mixture on the allocation fraction")
  second <- a$priors$rho
  first <- if (second$distribution == "point") prior("point", list(1 - second$lower)) else {
    if (second$distribution != "beta" || second$lower != 0 || second$upper != 1) {
      .unsupported("This allocation fraction")
    }
    prior("beta", list(second$parameters$beta, second$parameters$alpha))
  }
  shares <- list(first, second)
  zero <- list(.prior_component(prior("point", list(0))))
  if (label == "tau_total") {
    if (conditional && weights[1L] > 0) weights <- c(0, weights[-1L] / sum(weights[-1L]))
    return(c(.weight_parts(zero, weights[1L]), .weight_parts(.allocated_sd(total, first), weights[2L]),
             .weight_parts(.allocated_sd(total, second), weights[3L]), .weight_parts(total, weights[4L])))
  }
  for (j in 1:2) {
    if (label == paste0("tau(", keys[j], ")")) {
      active <- if (conditional) 1 else probability[j]
      return(c(.weight_parts(zero, 1-active), .weight_parts(.allocated_sd(total, shares[[j]]), active)))
    }
    if (label == paste0("tau2_prop(", keys[j], ")")) {
      prob <- weights[-1L]
      if (conditional) prob[3L - j] <- 0
      prob <- prob / sum(prob)
      return(c(.weight_parts(zero, prob[3L-j]), .weight_parts(list(.prior_component(prior("point",list(1)))), prob[j]),
               .weight_parts(list(.prior_component(shares[[j]])), prob[3L])))
    }
  }
  NULL
}
