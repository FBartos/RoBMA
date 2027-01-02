# Marginals of a declared Dirichlet are Beta laws. The stick coordinates
# store each concentration and the sum of those remaining after it.
# Model and estimand in .random_prior().
.dirichlet_margin <- function(laws, j) {
  p <- length(laws) + 1L
  if (p == 1L) return(prior("point", list(1)))
  alpha <- c(vapply(laws, function(law) law$parameters$alpha, 0), laws[[p-1L]]$parameters$beta)
  prior("beta", list(alpha[j], sum(alpha[-j])))
}

# Model and estimand in .allocated_sd().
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
# Model and estimand in .allocated_sd().
.fraction_factors <- function(share) {
  if (share$distribution == "product") return(c(.fraction_factors(share$left), .fraction_factors(share$right)))
  shapes <- .product_beta_shapes(share)
  if (is.null(shapes)) return(list(share))
  Map(function(alpha, beta) prior("beta", list(alpha, beta)), shapes$alpha, shapes$beta)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior of an SD allocated along a path
#'
#' Constructs continuous laws and atoms for `.allocation_prior_cases()` and `.random_prior()`.
#'
#' @section Model and estimand of an allocated SD and variance:
#' Given root SD \eqn{T}, fixed SD multiplier \eqn{k>0} and independent
#' variance fractions \eqn{U_i}, the block has variance \eqn{Y^2=k^2T^2U}
#' where \eqn{U=\prod_i U_i}. The displayed law is that of \eqn{Y=kT\sqrt U}
#' or its square under the declared root mixture.
#'
#' @section Derivation:
#' 1. Skip deterministic unit fractions. For a beta path use the cancellation
#'    in `.beta_product_probability()`. For the product of two continuous
#'    fractions \eqn{L,R} in the unit interval, conditioning on \eqn{R} gives
#'    \deqn{f_U(u)=\int_u^1 f_L(u/r)f_R(r)\frac{dr}{r}.}
#'    `.fraction_density()` passes beta shapes and interior points to
#'    `BayesTools::bt_beta_product_log_pdf()`. Otherwise set
#'    \eqn{p=F_R(u)}, \eqn{r=Q_R(p+(1-p)v)}. Use `BayesTools::bt_cdf()`,
#'    `BayesTools::bt_quantile()` and `BayesTools::bt_log_density()` on the
#'    respective laws, with weight \eqn{(1-p)/r} on the unit interval.
#' 2. Multiply `multiplier` by the component's SD factor. A fixed fraction
#'    rescales the root. A positive fixed root gives the square-root map of
#'    the fraction. Either zero gives a point at zero with unchanged mass.
#'    For a positive fixed root and an unreduced product, `.fraction_density()`
#'    returns zero at both endpoints even when the one-sided SD or variance
#'    density is positive or infinite.
#' 3. For a continuous root and beta product retain the affine root parameters
#'    for `.beta_product_scale_density()` and both SD and variance limits at
#'    zero. With one other fraction \eqn{U}, split the integral over the fraction at \eqn{m},
#'    \deqn{f_{T\sqrt U}(y)=\int_{u>m}\frac{f_T(y/\sqrt u)}{\sqrt u}dF_U(u)+\int_{t>y/\sqrt m}f_{\sqrt U}(y/t)\frac{dF_T(t)}{t}.}
#'    `.allocated_density()` integrates each part in the quantiles of its measure, with panels bounded by
#'    quantiles of both laws, so that a narrow or unbounded law is resolved. The limit at zero is that of
#'    `.split_zero_density()`. At a finite upper bound \eqn{H\sqrt h}, with densities
#'    \eqn{C_Td^{g-1}} of the total and \eqn{C_Ud^{b-1}} of the fraction at distance \eqn{d} from their
#'    bounds \eqn{H} and \eqn{h}, the density of \eqn{T\sqrt U} is of order \eqn{g+b-1} in the distance. The limit is zero for
#'    \eqn{g+b>1}, infinite for \eqn{g+b<1}, and otherwise
#'    \eqn{C_TC_U(2\sqrt h/H)^b h^{-g/2}\mathrm B(g,b)} (`.allocated_upper_density()`). For other
#'    supported paths, and for probabilities, average over nodes of \eqn{\sqrt U} by `.integrated_values()`.
#' 4. `.square_sd()` squares the external multiplier and the nonnegative
#'    coordinate, cancelling an inner unshifted square root when present.
#'    For \eqn{v>0}, \eqn{f_{Y^2}(v)=f_Y(\sqrt v)/(2\sqrt v)}.
#'
#' @section What must not change:
#' Square all scale factors exactly once and keep atoms separate.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis-allocations.R`
#'
#' @param parts Root laws with masses and multipliers.
#' @param share Prior on the path fraction.
#' @param multiplier Additional fixed SD factor.
#' @return Weighted components of the SD prior.
#' @noRd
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
    root_law <- total
    root_slope <- 1
    root_shift <- 0
    if (identical(total$distribution, "mapped") && identical(total$type, "affine")) {
      root_law <- total$law
      root_slope <- total$multiplier
      root_shift <- total$offset
    }
    if (!is.null(shapes)) {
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
    curve <- .scale_curve(total, nodes, "allocated standard deviation")
    if (inherits(share, "bt_law") && inherits(root_law, "bt_law") && root_slope > 0) {
      curve$split <- list(fixed = FALSE, law = root_law, slope = root_slope, shift = root_shift, split = list(law = share, reverse = FALSE))
      curve$singular <- identical(.allocated_zero_density(curve), Inf)
      curve$upper <- (root_shift + root_slope * root_law$upper) * sqrt(share$upper)
      curve$upper_density <- .allocated_upper_density(curve$split)
      curve$singular_upper <- identical(curve$upper_density, Inf)
    }
    .prior_component(curve, part$mass, multiplier)
  })
}

# Model and estimand in .allocated_sd().
.allocated_zero_density <- function(curve, power = 1L) {
  split <- curve$split
  if (split$shift != 0) return(NA_real_)
  tryCatch(.split_zero_density(split, power), error = function(e) NA_real_)
}

# Limit of the density of T * sqrt(U) at its finite upper bound
# Model and estimand in .allocated_sd().
.allocated_upper_density <- function(split) {
  share <- split$split$law
  top <- split$shift + split$slope * split$law$upper
  if (!is.finite(top)) return(0)
  total <- .root_endpoint_asymptotic(split$law, split$slope, split$shift, "upper")
  part <- .root_endpoint_asymptotic(share, 1, 0, "upper")
  order <- total$order + part$order
  if (!is.finite(order) || order > 1 + 1e-12 || total$coeff == 0 || part$coeff == 0) return(0)
  if (order < 1 - 1e-12) return(Inf)
  root <- sqrt(share$upper)
  total$coeff * part$coeff * (2 * root / top)^part$order / root^total$order * beta(total$order, part$order)
}

# Density of T * sqrt(U) for one share U without a closed form. Shares above 'middle' are
# integrated in the quantiles of U and the others, which need large T, in those of T. Each
# rule absorbs a pole of its own law, and the quantiles of both laws bound the panels.
# Model and estimand in .allocated_sd().
.allocated_density <- function(curve, x) {
  split <- curve$split
  root <- split$law
  share <- split$split$law
  rule <- .prior_nodes(prior("uniform", list(0, 1)), 16L)
  probs <- c(0, 1e-6, 1e-4, .01, .1, .25, .5, .75, .9, .99, 1 - 1e-4, 1 - 1e-6, 1)
  share_at <- BayesTools::bt_quantile(share, probs)
  total_at <- split$shift + split$slope * BayesTools::bt_quantile(root, probs)
  # The integral of 'value' over the probabilities of a law between two of its values
  panels <- function(cdf, quantile, from, to, at, value) {
    edges <- cdf(c(from, sort(at[at > from & at < to]), to))
    width <- diff(edges)
    edges <- edges[-length(edges)][width > 0]
    width <- width[width > 0]
    if (!length(width)) return(0)
    sum(as.numeric(outer(rule$mass, width)) * value(quantile(as.numeric(outer(rule$x, width)) + rep(edges, each = length(rule$x)))))
  }
  lower <- function(x, from, to, at) {
    panels(function(total) BayesTools::bt_cdf(root, (total - split$shift) / split$slope),
           function(p) split$shift + split$slope * BayesTools::bt_quantile(root, p), from, to, at,
           # Quantiles at probabilities that round to one can be infinite, where the density of the SD is zero.
           function(total) ifelse(total == Inf, 0, exp(.split_log_density_combined(split$split, rep(x, length(total)), total))))
  }
  vapply(x, function(x) {
    if (x < 0) return(0)
    if (is.finite(curve$upper) && abs(x - curve$upper) <= 1e-15 * curve$upper) return(curve$upper_density)
    if (x == 0) {
      zero <- .allocated_zero_density(curve)
      if (!is.na(zero)) return(zero)
      if (share_at[1L] > 0) return(0)
      return(lower(0, total_at[1L], total_at[length(probs)], total_at))
    }
    shares <- c(share_at, ifelse(total_at > 0, (x / total_at)^2, Inf))
    from <- max(share_at[1L], (x / total_at[length(probs)])^2)
    to <- min(share_at[length(probs)], if (total_at[1L] > 0) (x / total_at[1L])^2)
    if (from >= to) return(0)
    middle <- min(max(share_at[7L], from), to)
    if (middle == from || middle == to) middle <- (from + to) / 2
    upper <- panels(function(u) BayesTools::bt_cdf(share, u), function(p) BayesTools::bt_quantile(share, p), middle, to, shares, function(u) {
      total <- x / sqrt(u)
      exp(BayesTools::bt_log_density(root, (total - split$shift) / split$slope)) / (split$slope * sqrt(u))
    })
    upper + lower(x, x / sqrt(middle), x / sqrt(from), x / sqrt(shares))
  }, 0)
}

# Distinct splits along an allocation path are independent. If the
# concentration of a parent matches the sum of its children's, their
# product reduces to a single Beta by Dirichlet neutrality.
# Model and estimand in .allocated_sd().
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

# Model and estimand in .allocated_sd().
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

# Model and estimand in .allocation_prior_cases().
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Displayed prior conditional on allocation events
#'
#' Converts the cases of `.scalar_target()` to prior components for a random selector.
#'
#' @section Model and estimand of the prior under a gate event:
#' For root and gate states \eqn{g} of probabilities \eqn{p_g}, let \eqn{E}
#' contain the defined states satisfying the requested conditioning. For
#' the reported quantity \eqn{Y_g} the target measure is
#' \deqn{\sum_{g\in E}\frac{p_g}{\sum_{h\in E}p_h}\mathcal L(Y_g\mid g).}
#'
#' @section Derivation:
#' 1. `.scalar_prior_cases()` supplies the eligible branches. Divide each
#'    probability by `denominator`. A fixed case gives a point at `shift`.
#' 2. Otherwise form the root \eqn{b+aR} from `shift` and `slope`, keeping
#'    a pure scale outside the law. Complement reversed shares and combine
#'    the remaining beta splits with `.allocated_sd()`.
#'    `BayesTools::bt_total_budget_fraction()` combines the splits of a divided total.
#' 3. Apply `.square_sd()` for `power` two. `.weight_parts()` multiplies all
#'    masses by the enclosing probability when combining component lists.
#'
#' @section What must not change:
#' Use the same event as the hypothesis, including structural zeros and ones.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis-allocations.R`
#'
#' @param a Prepared analysis.
#' @param label Random quantity.
#' @param conditional Whether to restrict to included cases.
#' @param standardized Whether to retain fitted units.
#' @return Normalized list of prior components.
#' @noRd
.allocation_prior_cases <- function(a, label, conditional, standardized = FALSE, component = "random") {
  target <- .scalar_target(a, label, standardized, component)
  if (is.null(target)) .unsupported(paste("A marginal prior for", label))
  cases <- .scalar_prior_cases(target, conditional)
  denominator <- sum(vapply(cases, function(s) s$probability, 0))
  parts <- lapply(cases, function(s) {
    mass <- s$probability / denominator
    if (s$fixed) return(.prior_component(prior("point", list(s$shift)), mass))
    if (!is.null(s$projected)) return(.prior_component(s$law, mass, if (is.null(s$projected$info$multiplier)) 1 else s$projected$info$multiplier))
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

# A split has no prior conditional on a heterogeneity that no model has.
# Model and estimand in .random_prior().
.require_heterogeneity <- function(a, conditional) {
  if (conditional && !isFALSE(a$averaged) && .heterogeneity_absent(a)) {
    .density_stop("The requested scalar has no eligible prior state.", kind = "method")
  }
}

# The coefficient and the enclosing block use independent allocation
# coordinates. Form their joint multiplier before integrating the root
# SD law, so each gate and each split enters the display exactly once.
# Model and estimand in .random_prior().
.block_prior <- function(a, block, standardized, conditional) {
  j <- block$index
  plan <- a$mv$components[[j]]
  if (is.null(plan) || length(plan$axis_ids)) return(NULL)
  field <- block$field
  if (startsWith(field, "rho(") || startsWith(field,"rho_total(") || field == "rho") {
    return(.correlation_prior(plan, field, standardized))
  }
  variance <- startsWith(field, "tau2(")
  source <- if (variance || startsWith(field, "tau(")) .sd_source(plan, field, standardized)
  if (!is.null(source) && is.null(source$component)) {
    return(.allocation_prior_cases(a, paste0(block$key, ": ", field), conditional, standardized))
  }
  pos <- if (is.null(source)) match(sub("^[^(]+\\((.*)\\)$", "\\1", field), .sd_labels(plan)) else source$component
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
  multiplier <- source$multiplier * sqrt(prod(vapply(path, function(step) step$multiplier, 0)))
  if ((is.null(a$component_scale) || .is_allocated(a, j)) && !is.null(.allocation_axis(a))) {
    return(.allocation_prior_cases(a, paste0(block$key, ": ", field), conditional, standardized))
  }
  if (!is.null(a$component_scale)) {
    root <- a$component_scale$roots[[a$component_scale$block_root[j]]]
    total <- .scale_prior(a, "tau", TRUE, conditional, root)
  } else total <- .scale_prior(a, "tau", TRUE, conditional)
  parts <- .allocated_sd(total, .path_fraction(path), multiplier)
  if (variance) parts <- .square_sd(parts)
  if (!conditional && length(a$mv$switches)) {
    gates <- if (length(a$mv$gate_paths)) a$mv$gate_paths[[block$key]] else a$mv$switches[block$key]
    active <- prod(a$model$inclusion[gates[!is.na(gates)]])
    parts <- c(.weight_parts(list(.prior_component(prior("point", list(0)))), 1-active),
               .weight_parts(parts, active))
  }
  parts
}

# Model and estimand in .allocated_sd().
.square_sd <- function(parts) {
  lapply(parts, function(part) {
    source <- part$law
    if (source$distribution == "mapped" && source$type == "sqrt" && source$offset == 0) {
      return(.prior_component(source$law, part$mass, (part$multiplier * source$multiplier)^2))
    }
    .prior_component(.mapped_prior(source, "square"), part$mass, part$multiplier^2)
  })
}

# Model and estimand in .random_prior().
.correlation_prior <- function(plan, label, standardized) {
  rotation <- .rotated_correlation(list(mv = list(structure = plan), priors = plan$laws), label, standardized)
  if (!is.null(rotation)) {
    law <- list(distribution = "rotation", label = "original-unit correlation",
                state = rotation$cases[[1L]], lower = -1, upper = 1)
    return(list(.prior_component(law)))
  }
  label <- .pair_label(plan, label)
  if (.is_projected(plan, label, standardized)) return(.projected_prior(plan, label, standardized))
  if (!is.null(plan$cor_id)) {
    if (!label %in% .correlation_aliases(plan)) return(NULL)
    return(list(.prior_component(plan$laws[[plan$cor_id]])))
  }
  if (!label %in% names(.cpc_labels(plan))) return(NULL)
  list(.prior_component(.mapped_prior(plan$laws$cpc2x1, "affine", 2, -1)))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Marginal prior of a random component
#'
#' Resolves a random quantity for `.prior_request()` from its SD owner, fractions and correlation law.
#'
#' @section Model and estimand of the random block prior:
#' For a Gaussian random block with root SD \eqn{T}, enclosing variance
#' fraction and factor product \eqn{P} and local variance factors \eqn{mW_j},
#' the coefficient variance is \eqn{T^2PmW_j}. A homogeneous block has
#' \eqn{mW_j=1}. The prior target is the distribution of the requested SD,
#' variance, fitted share, multiplier or correlation under its defining event.
#'
#' @section Derivation:
#' 1. Select the root by `.scale_prior()` at the fitted origin. For the ordinary cluster model
#'    \eqn{P=\rho} between clusters and \eqn{P=1-\rho} within clusters.
#'    Reflection maps bounds to \eqn{[1-H,1-L]} with unit absolute Jacobian.
#'    Swap beta shapes, reflect a normal mean or reverse a point or uniform interval.
#' 2. Recover Dirichlet concentrations from stick alphas and the final beta.
#'    As in `.allocation_share()`, \eqn{W_j} has shapes
#'    \eqn{\alpha_j,\sum_{k\ne j}\alpha_k} or is one for a single child.
#'    The variance multiplier is \eqn{mW_j} and its square root is the SD
#'    multiplier. `.block_prior()` combines independent splits by
#'    `.allocation_prior_cases()` or `.allocated_sd()`. An SD in original units that is a multiple
#'    of one fitted SD takes this factor. Other SDs use `.converted_parts()`.
#' 3. For a direct correlation use its declared law. For an LKJ pair use
#'    `.cpc_target()`'s marginal map. Use `.rotation_probability()` for
#'    shifted pairs and `.projected_prior()` for a centered factor and other converted pairs.
#' 4. For two separately switched intercepts without a tree let
#'    \eqn{W=(1-\rho,\rho)} and independent gates \eqn{G_j} have probabilities
#'    \eqn{\pi_j}. The retained total and share are
#'    \deqn{T_{\rm total}=T\sqrt{G_1 W_1+G_2 W_2},\qquad S_j=\frac{G_jW_j}{G_1W_1+G_2W_2}.}
#'    `weights` are the products of the two Bernoulli probabilities in order
#'    00, 10, 01, 11. For an SD a closed gate gives zero. Shares require
#'    positive variance. A sole positive block gets one, its sibling zero.
#'    Conditional totals require an open gate, conditional shares both.
#'    Reweight the remaining cases to unit mass.
#'
#' @section What must not change:
#' A declared tree uses its own gate rules. Keep common, allocated and
#' realized scales distinct. Refuse unsupported joint scale projections.
#'
#' @section Decisions:
#' * `2026-10-26-rescaled-sd-keeps-its-exact-prior`
#' * `2027-01-01-adjusted-heterogeneity-at-the-mean`
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis-allocations.R`
#' * `tests/testthat/test-explicit-sd.R`
#'
#' @param a Prepared analysis.
#' @param label Random quantity.
#' @param standardized Whether to retain fitted units.
#' @param conditional Whether to condition on inclusion.
#' @return Projected prior components or NULL for a different selector.
#' @noRd
.random_prior <- function(a, label, standardized, conditional) {
  if (!is.null(a$budget) && label == "total_heterogeneity") return(if (conditional) list(.prior_component(BayesTools::bt_total_budget_total(a$budget))) else .total_prior(a))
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
    parts <- if (sd_label == "tau") .scale_prior(a, "tau", TRUE, conditional) else
      .random_prior(a, sd_label, standardized, conditional)
    if (is.null(parts)) return(NULL)
    return(.square_sd(parts))
  }
  if (a$multilevel && is.null(a$mv) && label %in% c("tau(between)", "tau(within)")) {
    total <- .scale_prior(a, "tau", TRUE, conditional)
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
    if (label == "tau_common" && .mean_variance_anchor(a)) return(.scale_prior(a, "tau", TRUE, conditional))
    if (grepl("^tau[(]", label) && label %in% .sd_fields(plan)) {
      source <- .sd_source(plan, label, standardized)
      if (is.null(source$component)) return(.allocation_prior_cases(a, label, conditional, standardized))
      share <- if (.mean_variance_anchor(a)) .dirichlet_margin(plan$laws[paste0("share", seq_len(p-1L))], source$component) else prior("point", list(1))
      dimension <- if (.mean_variance_anchor(a)) .allocation_multiplier(plan) else 1
      return(.allocated_sd(.scale_prior(a, "tau", TRUE, conditional), share, source$multiplier * sqrt(dimension)))
    }
    for (j in seq_len(p)) {
      target <- paste0("(", .sd_labels(plan)[j], ")")
      if (!label %in% paste0(c("tau2_prop", "tau2_mult", "tau_mult"), target)) next
      heterogeneous <- .mean_variance_anchor(a)
      if (heterogeneous) .require_heterogeneity(a, conditional)
      share <- if (heterogeneous) .dirichlet_margin(plan$laws[paste0("share", seq_len(p-1L))], j) else
        prior("point", list(1))
      dimension <- if (!heterogeneous) 1 else .allocation_multiplier(plan)
      if (label == paste0("tau2_prop", target)) {
        if (!heterogeneous) .invalid("No variance share was allocated to this coefficient.")
        return(list(.prior_component(share)))
      }
      if (label == paste0("tau2_mult", target)) return(list(.prior_component(share, multiplier = dimension)))
      return(list(.prior_component(.mapped_prior(share, "sqrt", sqrt(dimension)))))
    }
  }
  if (length(keys) == 1L && label == paste0("tau(", keys, ")")) return(.scale_prior(a, "tau", TRUE, conditional))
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
  total <- if (is.na(share_id)) .scale_prior(a, "tau", TRUE, conditional) else NULL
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

# Model and estimand in .random_prior().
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior projections of independent SD declarations
#'
#' Supplies explicit random-axis priors to `.prior_request()`.
#'
#' @section Model and estimand of an explicit axis or its common scale:
#' Let Gaussian random coefficients have covariance \eqn{D R D} with
#' independently declared diagonal SDs \eqn{S_j}. The common scale is
#' \eqn{A=\sqrt{\sum_j S_j^2/p}}. A coefficient in basis row \eqn{w}
#' has variance \eqn{w^\top D R D w}. Fitted fractions are ratios of
#' squared SDs to their sum.
#'
#' @section Derivation:
#' 1. Keep each declared law with its component probabilities. For an unmixed
#'    row multiply its SD by the absolute basis coefficient. Fixed SDs give
#'    \eqn{A^2} and the shares directly.
#' 2. For independent half-normal SDs of common scale \eqn{\sigma}, use
#'    `.independent_share()`. Dividing their gamma sum by \eqn{p} multiplies
#'    its rate by \eqn{p}. Thus `shape` is \eqn{p/2} and
#'    \deqn{A^2\sim\operatorname{Gamma}(p/2,p/(2\sigma^2)).}
#'    Apply the fitted variance multiplier to the beta share and take a
#'    square root for an SD multiplier.
#' 3. An SD that mixes several SDs has the law of `.converted_parts()`.
#' 4. Use the same share in `.rotated_correlation()` for a shifted pair.
#'    Other correlations have the laws of `.correlation_prior()`.
#'
#' @section What must not change:
#' The derived gamma sum and beta fraction require a common half-normal
#' scale. Their use does not introduce new sampled parameters.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-explicit-sd.R`
#'
#' @param a Prepared analysis.
#' @param parameter Requested axis or summary.
#' @param standardized Whether to retain fitted units.
#' @return Named components for a supported projection or NULL for another selector.
#' @noRd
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
    if (key %in% .sd_fields(plan)) {
      source <- .sd_source(plan, key, standardized)
      if (!is.null(source$component)) return(answer(laws[[source$component]], source$multiplier, square = variance))
      parts <- .converted_parts(plan, source$quantity)
      return(setNames(list(if (variance) .square_sd(parts) else parts), requested))
    }
    if (startsWith(label, "rho") || label == "correlation") {
      parts <- .correlation_prior(plan, label, standardized)
      if (!is.null(parts)) return(setNames(list(parts), requested))
    }
  }
  NULL
}
