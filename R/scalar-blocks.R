# A qualified random term has two owners: the block's variance split
# and the coefficient split inside that block. Resolve both from the
# bound model. Unrecognized coordinates must not fall through to a root.
.block_label <- function(a, label) {
  blocks <- names(a$mv$blocks)
  if (!length(blocks)) return(NULL)
  ref <- .parse_parameter_ref(label, blocks = blocks)
  if (!is.null(ref$owner) && ref$owner %in% blocks && .is_block_field(ref)) {
    return(list(key = ref$owner, index = match(ref$owner, blocks), field = ref$field, ref = ref))
  }
  NULL
}

# Explicit coefficient SDs are primitives. In particular a declaration on
# all axes does not introduce latent Dirichlet proportions. For independent
# equal-scale half-Normal SDs only, squared proportions and the total are
# independent, so that a derived share has an exact beta chart.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Shares from independently declared coefficient SDs
#'
#' Supplies the prior for `.axis_prior()`, `.axis_target()` and a rotated correlation.
#'
#' @section Model and estimand of an independent axis share:
#' For a Gaussian random block with fitted SDs \eqn{S_1,\ldots,S_p}, set
#' \eqn{T=\sum_j S_j^2}. When \eqn{T>0}, the fitted variance share is
#' \eqn{U_j=S_j^2/T}. Relative to the root mean square SD, the SD and
#' variance multipliers are \eqn{\sqrt{pU_j}} and \eqn{pU_j}.
#'
#' @section Derivation:
#' 1. Fixed SDs give the ratio directly unless all vanish. For independent
#'    half-normal SDs of common scale \eqn{\sigma}, the map \eqn{x=s^2}
#'    divides the doubled normal density by \eqn{2\sqrt{x}}, giving
#'    \deqn{f_X(x)=\frac{e^{-x/(2\sigma^2)}}{\sqrt{2\pi\sigma^2 x}},\qquad x>0.}
#' 2. These gamma variables have common rate \eqn{1/(2\sigma^2)}.
#'    By `.allocation_share()`, `index` therefore has the
#'    \eqn{\operatorname{Beta}(1/2,(p-1)/2)} law independently of
#'    \eqn{T\sim\operatorname{Gamma}(p/2,1/(2\sigma^2))}.
#' 3. `.axis_target()` attaches the replacement groups to the share or uses
#'    a fixed \eqn{\sqrt p} times its square root. For a physical SD use the
#'    actual axis prior, mixture membership and absolute diagonal basis factor.
#'    Square the result for variance.
#'
#' @section What must not change:
#' These are derived proportions. Unequal scales do not justify the same beta law.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-explicit-sd.R`
#'
#' @param a Analysis with the axis priors.
#' @param plan Bound random block.
#' @param index Axis selected within the block.
#' @return A point or beta share specification, or NULL when unavailable.
#' @noRd
.independent_share <- function(a, plan, index) {
  ids <- plan$axis_ids
  laws <- a$priors[ids]
  n <- length(ids)
  if (all(vapply(laws, function(law) law$distribution == "point", logical(1)))) {
    square <- vapply(laws, function(law) law$lower^2, 0)
    if (!sum(square)) return(NULL)
    return(list(id = ids[index], law = prior("point", list(unname(square[index] / sum(square)))), reverse = FALSE))
  }
  half <- vapply(laws, function(law) {
    law$distribution == "normal" && law$parameters$mean == 0 && law$lower == 0 && law$upper == Inf
  }, logical(1))
  if (!all(half) || length(unique(vapply(laws, function(law) law$parameters$sd, 0))) != 1L) return(NULL)
  list(id = ids, law = prior("beta", list(.5, (n - 1) / 2)), reverse = FALSE,
       selected = index, other = setdiff(seq_len(n), index), independent = TRUE)
}

.axis_fields <- function(a, plan) {
  if (!length(plan$axis_ids)) return(character())
  shares <- if (!is.null(.independent_share(a, plan, 1L))) c("tau2_prop", "tau_mult", "tau2_mult")
  c(.sd_fields(plan, c("tau", "tau2")), unlist(lapply(shares, function(key) paste0(key, "(", .sd_labels(plan), ")")), use.names = FALSE))
}

# Model and estimand in .independent_share().
.axis_target <- function(a, plan, field, name, standardized, block = 1L) {
  if (!field %in% .axis_fields(a, plan)) {
    .density_stop("Select an independent axis SD or a supported derived share.", kind = "method")
  }
  ref <- .parse_parameter_ref(field)
  key <- ref$key
  source <- if (key %in% c("tau", "tau2")) .sd_source(plan, field, standardized)
  index <- if (is.null(source)) match(if (is.null(ref$arg)) field else ref$arg, .sd_labels(plan)) else source$component
  id <- plan$axis_ids[index]
  rows <- rep(TRUE, nrow(a$draws))
  if (!is.null(source) && is.null(index)) {
    values <- .projected_values(a, block, sub("^tau2", "tau", field), standardized)
    branches <- .projected_cases(.converted_parts(plan, source$quantity), values, if (length(values)) .plan_draws(a, block, plan))
  } else if (key %in% c("tau", "tau2")) {
    law <- a$priors[[id]]
    scale <- source$multiplier
    choice <- .mixture_choice(a, id)
    branches <- if (!inherits(law, "bt_mixture")) list(.scalar_case(id, law, rows, 1, slope = scale)) else {
      if (!length(choice)) .invalid("Missing component membership.")
      lapply(seq_along(law$laws), function(k) .scalar_case(id, law$laws[[k]], choice == k, law$probability[k], slope = scale))
    }
  } else {
    split <- .independent_share(a, plan, index)
    if (key == "tau2_prop") {
      branch <- .scalar_case(split$id, split$law, rows, 1)
      if (!branch$fixed) branch$allocation <- split
    } else {
      branch <- .scalar_case(id, prior("point", list(sqrt(length(plan$axis_ids)))), rows, 1, split = split)
    }
    branches <- list(branch)
  }
  list(weights = setNames(1, name), gate = name, term = name, component = "random",
       cases = branches, power = if (key %in% c("tau2", "tau2_mult")) 2L else 1L, offset = 0)
}

.block_catalog <- function(a) {
  if (!length(a$mv$components)) return(character())
  fields <- lapply(seq_along(a$mv$components), function(j) {
    plan <- a$mv$components[[j]]
    if (is.null(plan)) return(character())
    prefix <- paste0(names(a$mv$blocks)[j], ": ")
    if (length(plan$axis_ids)) return(paste0(prefix, c(.axis_fields(a, plan), .correlation_aliases(plan))))
    labels <- .sd_fields(plan, c("tau", "tau2"))
    if (.mean_variance_anchor(a, j)) {
      labels <- c(labels, paste0("tau2_prop(", .sd_labels(plan), ")"),
                  paste0("tau_mult(", .sd_labels(plan), ")"), paste0("tau2_mult(", .sd_labels(plan), ")"))
    }
    aggregate <- if (.mean_variance_anchor(a, j)) c("tau_common", "tau2_common") else c("tau", "tau2")
    paste0(prefix, c(labels, aggregate, .correlation_aliases(plan)))
  })
  unlist(fields, use.names = FALSE)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Scalar hypotheses within a named random block
#'
#' Combines the block SD and coefficient allocation for `.scalar_target()`.
#'
#' @section Model and estimand of a coefficient SD, variance, share or multiplier:
#' For centered Gaussian coefficients in block \eqn{b}, let \eqn{T_b}
#' be its fitted SD scale and \eqn{U_j} the local Dirichlet fraction.
#' With variance multiplier \eqn{m}, the fitted covariance has diagonal
#' \deqn{V_j=T_b^2 m U_j.}
#' For a mean-variance allocation \eqn{m=p} so the mean of the \eqn{p}
#' variances is \eqn{T_b^2}. A total-variance split uses \eqn{m=1}.
#' The SD is \eqn{\sqrt{V_j}}. The fitted share \eqn{U_j} requires positive
#' block variance. Multipliers \eqn{\sqrt{mU_j},mU_j} exist even on excluded rows.
#'
#' @section Derivation:
#' 1. Use the block's own scale from `.scale_target()` or the cases for
#'    \eqn{T_b} from `.allocation_cases()`. An aggregate stops here.
#'    Independent axes and correlations have separate targets.
#' 2. Recover the local shapes from the stick alphas and final beta.
#'    `.allocation_share()` supplies the marginal. Multiply both affine
#'    coefficients by \eqn{\sqrt m} and append the share once. Without a local
#'    allocation the factor is one. An unmixed original SD also takes the
#'    absolute diagonal entry of `basis`.
#' 3. For the share retain the union of rows with nonzero block scale.
#'    For a multiplier sum `probability` over included cases and take the union
#'    of their rows as `event`. Give the same multiplier law to the complementary
#'    event with the remaining mass. Conditional tests keep the included branch.
#'    Set `power` to two for variance and variance multipliers.
#'
#' @section What must not change:
#' Use the declared scale owner and multiplier. Keep fitted shares on their fitted basis.
#' Do not require positive heterogeneity for a multiplier.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis-allocations.R`
#'
#' @param a Prepared analysis.
#' @param block Qualified selector with block index and field.
#' @param standardized Whether to retain fitted units.
#' @param component Requested model component.
#' @return Scalar cases, conditioning label and reporting power.
#' @noRd
.block_target <- function(a, block, standardized, component) {
  plan <- a$mv$components[[block$index]]
  aggregate <- block$field %in% c("tau", "tau2", "tau_common", "tau2_common")
  # The SD of an allocated block comes from its tree.
  own_scale <- !is.null(a$component_scale) && !.is_allocated(a, block$index)
  # The SD of the block is the root of its own scale, unless its axes have separate SDs.
  own_root <- aggregate && own_scale && !length(.effect_plan(a, block$index)$axis_ids)
  if (!component %in% c("auto", "random", if (own_root) "scale")) .invalid("Use the random component for a block coefficient.")
  if (aggregate && .mean_variance_anchor(a, block$index)) {
    block$field <- paste0(sub("_common$", "", block$field), "_common")
  }
  if (aggregate && is.null(a$component_scale) && length(a$mv$blocks) == 1L) {
    # The SD of an only block is that of the model.
    target <- if (is.null(a$scale)) .scalar_target(a, "tau2", standardized) else .scale_target(a, "tau", standardized)
    target$term <- paste0(block$key, ": ", block$field)
    target$weights <- setNames(1, target$term)
    target$power <- if (startsWith(block$field, "tau2")) 2L else 1L
    target$component <- "random"
    return(target)
  }
  if (is.null(plan)) {
    if (aggregate && length(a$mv$structure$axis_ids)) {
      .density_stop(paste0("The coefficients have independent SDs. Test one of them, such as 'tau(", rev(.sd_labels(a$mv$structure))[1L], ")'."),
                    kind = "method")
    }
    if (!is.null(a$mv$structure) && !own_root) {
      return(.scalar_target(a, block$field, standardized, component))
    }
    if (!aggregate && !block$field %in% c("tau(intercept)", "tau2(intercept)")) {
      .invalid("The named random intercept block has no such coefficient.")
    }
    variance <- startsWith(block$field, "tau2")
    if (own_scale) {
      root <- a$component_scale$roots[[a$component_scale$block_root[block$index]]]
      target <- .scale_target(a, root$id, standardized, list(logged = FALSE, root = root))
      if (length(root$blocks) > 1L) {
        split <- Find(function(x) identical(x$kind, "share") && identical(x$block_key, block$key), .component_scale_local_map(a))
        if (is.null(split)) .unsupported("A shared block SD")
        target$cases <- lapply(target$cases, .append_share, .allocation_share(split$axis, split$index))
      }
      target$term <- paste0(block$key, ": ", block$field)
      target$weights <- setNames(1, target$term)
      target$power <- if (variance) 2L else 1L
      target$component <- "random"
      return(target)
    }
    name <- paste0(if (variance) "tau2(" else "tau(", block$key, ")")
    return(.scalar_target(a, name, standardized, component))
  }
  name <- paste0(block$key, ": ", block$field)
  if (startsWith(block$field, "rho")) return(.block_correlation(a, block, standardized))
  if (length(plan$axis_ids)) return(.axis_target(a, plan, block$field, name, standardized, block$index))
  ref <- if (!is.null(block$ref)) block$ref else .parse_parameter_ref(block$field)
  key <- ref$key
  coefficient <- if (is.null(ref$arg)) block$field else ref$arg
  sd <- key %in% c("tau", "tau2") && !aggregate
  source <- if (sd) .sd_source(plan, block$field, standardized)
  pos <- if (!sd) match(coefficient, .sd_labels(plan)) else if (is.null(source$component)) 0L else source$component
  if ((!aggregate && is.na(pos)) || !name %in% .block_catalog(a)) {
    .invalid("The requested coefficient is absent from the named random block.")
  }
  axis <- .allocation_axis(a)
  cond_text <- NULL
  if (own_scale) {
    root <- a$component_scale$roots[[a$component_scale$block_root[block$index]]]
    if (length(root$blocks) != 1L) .unsupported("A coefficient SD with a shared component scale")
    cases <- .scale_target(a, root$id, standardized, list(logged = FALSE, root = root))$cases
  } else {
    if (is.null(axis)) .unsupported("A nested or varying block scale")
    alloc_tgt <- .allocation_cases(a, axis, paste0("tau(", block$key, ")"))
    cases <- alloc_tgt$cases
    cond_text <- alloc_tgt$condition_text
  }
  pub_gate <- .component_coordinate(a$mv, name, public = TRUE)
  if (aggregate) {
    return(list(weights = setNames(1, name), gate = pub_gate, term = name, component = "random",
                cases = cases, power = if (startsWith(block$field, "tau2")) 2L else 1L, offset = 0,
                condition_text = cond_text))
  }
  if (sd && is.null(source$component)) {
    values <- .projected_values(a, block$index, sub("^tau2", "tau", block$field), standardized)
    return(list(weights = setNames(1, name), gate = pub_gate, term = name, component = "random",
                cases = .converted_cases(cases, a, block$index, plan, source$quantity, values), power = if (key == "tau2") 2L else 1L, offset = 0,
                condition_text = cond_text))
  }
  multiplier <- if (sd) source$multiplier else 1
  local <- NULL
  if (.mean_variance_anchor(a, block$index)) {
    p <- length(.sd_labels(plan))
    slots <- paste0("share", seq_len(p - 1L))
    ids <- unname(a$mv$component_plan$ids[[block$index]][slots])
    if (anyNA(ids) || !all(ids %in% names(a$priors))) .invalid("Missing block allocation coordinates.")
    alpha <- vapply(a$priors[ids], function(law) law$parameters$alpha, 0)
    alpha <- c(alpha, a$priors[[ids[length(ids)]]]$parameters$beta)
    local <- .allocation_share(list(ids = ids, alpha = alpha, order = seq_along(alpha)), pos)
    multiplier <- multiplier * sqrt(.allocation_multiplier(plan))
  }
  if (sd) {
    cases <- lapply(cases, function(s) {
      if (s$fixed && s$shift == 0) return(s)
      s$shift <- s$shift * multiplier
      s$slope <- s$slope * multiplier
      .append_share(s, local)
    })
  } else {
    rows <- Reduce("|", lapply(cases, function(s) s$rows & !(s$fixed && s$shift == 0)))
    if (key == "tau2_prop") {
      branch <- .scalar_case(local$id, local$law, rows, 1)
      branch$allocation <- local
      if (own_scale) {
        rid <- root$id
        pub_root <- .scale_root_label(a, root)
        m_r <- if (rid %in% names(a$model$inclusion)) a$model$inclusion[[rid]] else 1
        p_on <- .law_positive_prob(a$priors[[rid]])
        p_off <- .law_positive_prob(a$nulls[[rid]])
        on_zero <- m_r > 0 && p_on < 1
        off_zero <- (1 - m_r) > 0 && p_off < 1
        cond_text <- if (!on_zero && !off_zero) {
          NULL
        } else if (!on_zero && p_off == 0) {
          paste0("inclusion of ", pub_root)
        } else if (p_on == 0 && !off_zero) {
          paste0("exclusion of ", pub_root)
        } else {
          paste0("positive ", pub_root)
        }
      } else {
        has_zero <- any(vapply(cases, function(s) isTRUE(s$fixed) && s$shift == 0, logical(1L)))
        inc_zero <- any(vapply(cases, function(s) isTRUE(s$include) && isTRUE(s$fixed) && s$shift == 0, logical(1L)))
        off_pos <- any(vapply(cases, function(s) !isTRUE(s$include) && !(isTRUE(s$fixed) && s$shift == 0), logical(1L)))
        if (!has_zero) {
          cond_text <- NULL
        } else if (off_pos) {
          if (is.null(cond_text) || identical(cond_text, "inclusion of tau")) {
            cond_text <- "positive tau"
          } else {
            cond_text <- paste0(cond_text, " with positive tau")
          }
        } else if (inc_zero) {
          cond_text <- if (is.null(cond_text)) "positive tau" else paste0(cond_text, " with positive tau")
        }
      }
    } else {
      on <- vapply(cases, function(s) isTRUE(s$include), NA)
      event <- Reduce("|", lapply(cases[on], `[[`, "rows"), logical(length(cases[[1L]]$rows)))
      branch <- .multiplier_cases(multiplier, local, event, sum(vapply(cases[on], `[[`, 0, "probability")))
      if (own_scale) cond_text <- if (!all(on)) paste0("inclusion of ", .scale_root_label(a, root))
    }
    cases <- if (key == "tau2_prop") list(branch) else branch
  }
  list(weights = setNames(1, name), gate = pub_gate, term = name, component = "random",
       cases = cases, power = if (key %in% c("tau2", "tau2_mult")) 2L else 1L, offset = 0,
       condition_text = cond_text)
}

# A multiplier has the same law whether its block is included or not. Results
# conditional on inclusion use the draws of the block.
# Model and estimand in .block_target().
.multiplier_cases <- function(multiplier, split, event, probability) {
  law <- prior("point", list(multiplier))
  list(.scalar_case("tau", law, event, probability, split = split),
       .scalar_case("tau", law, !event, 1 - probability, FALSE, split = split))
}

# Conditional on the within-block fraction v, the coefficient SD is
# sqrt(v) times the allocated block SD. Integrate the prior exactly in
# that chart and retain the sampled fraction on the posterior side.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Two fractions of a fixed variance
#'
#' Handles the fixed-root fallback of `.scalar_probability()` when the beta product method does not apply.
#'
#' @section Model and estimand of a nested SD:
#' For independent continuous fractions \eqn{U,V} of block and coefficient
#' variance and fixed scale \eqn{M>0}, the SD is \eqn{X=M\sqrt{UV}}.
#' We need the strict tails and density at \eqn{x}.
#'
#' @section Derivation:
#' 1. For \eqn{0<x<M} put `low` \eqn{l=(x/M)^2}. If \eqn{V<l}
#'    the whole conditional law lies below \eqn{x}. Otherwise compare
#'    \eqn{U} with \eqn{l/V} using `.split_law()`.
#'    \deqn{F_X(x)=F_V(l)+\int_l^1 F_U(l/v) f_V(v)\,dv.}
#' 2. Integrate the upper tail over the same interval. Differentiating cancels
#'    the two lower-limit terms and gives
#'    \deqn{f_X(x)=\int_l^1 f_U(l/v)\frac{2x}{M^2v} f_V(v)\,dv.}
#'    `BayesTools::bt_cdf()` and `BayesTools::bt_log_density()` evaluate the
#'    secondary law directly. This fallback applies reversal only to the
#'    primary split, so the secondary law must already describe \eqn{V}.
#'    At zero use `.multi_split_zero_density()`.
#'
#' @section What must not change:
#' Include the full lower interval in the CDF and the reciprocal fraction in the Jacobian.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-prior-variance.R`
#' * `tests/testthat/test-maths-prior-variance-identities.R`
#' * `maths/checks/prior-variance-identities.wl`
#'
#' @param state Case with fixed maximum and two splits.
#' @param at SD threshold.
#' @return Density, strict tails and zero atom mass.
#' @noRd
.secondary_probability <- function(state, at) {
  sec <- state$secondary
  law <- sec$law
  state$secondary <- NULL
  if (at < 0) return(list(density = 0, below = 0, above = 1, atom = 0))
  maximum <- state$shift
  if (at >= maximum) return(list(density = 0, below = 1, above = 0, atom = 0))
  low <- (at / maximum)^2
  if (at == 0) {
    state$secondary <- sec
    return(list(density = .multi_split_zero_density(state, 1L), below = 0, above = 1, atom = 0))
  }
  moment <- function(field) {
    integrand <- function(v) {
      z <- .split_law(state$split, low / v)
      value <- if (field == "density") z$density * (2 * at / maximum^2) / v else z[[field]]
      value * exp(BayesTools::bt_log_density(law, v))
    }
    tryCatch(stats::integrate(integrand, low, 1, rel.tol = 1e-6, abs.tol = 1e-10)$value,
             error = function(e) .density_stop("The nested coefficient prior integral did not converge.", kind = "method"))
  }
  list(density = moment("density"), below = BayesTools::bt_cdf(law, low) + moment("below"),
       above = moment("above"), atom = 0)
}

.scalar_catalog <- function(a) {
  plan <- a$mv$structure
  p <- length(.sd_labels(plan))
  blocks <- names(a$mv$blocks)
  tree <- .allocation_axis(a)
  allocated <- is.null(a$mv$component_plan) || !is.null(tree)
  labels <- character()
  if (!is.null(a$component_scale)) {
    for (root in a$component_scale$roots) {
      if (length(root$axis_ids)) next
      labels <- c(labels, root$id, paste0("log_", root$id, "_intercept"),
                  if (length(root$ids)) paste0(if (isTRUE(root$allocated)) root$label else .scale_root_label(a, root), ": exp(intercept)"))
    }
    cs_loc <- c(names(tree$selectors), unique(vapply(.component_scale_local_map(a), `[[`, "", "public_label")))
    return(unique(c(labels, cs_loc, .axis_fields(a, plan), names(.cpc_labels(plan)), .all_projected(plan), .rotation_labels(a),
                    .block_catalog(a), intersect(c("PET","PEESE"), a$bias$kind))))
  }
  labels <- c("tau2", if (!is.null(a$budget)) c("total_heterogeneity", "R2"))
  if (length(blocks) == 1L && is.null(plan) && is.null(a$mv$component_plan)) {
    labels <- c(labels, paste0(c("tau(", "tau2("), blocks, ")"))
  }
  if (length(blocks) > 1L && allocated) labels <- c(labels, "tau_total", "tau2_total")
  if (!is.null(plan) && .mean_variance_anchor(a)) labels <- c(labels, "tau_common", "tau2_common")
  if (p > 0L) {
    labels <- c(labels, .sd_fields(plan, c("tau", "tau2")))
  }
  if (length(blocks) > 1L && allocated) {
    labels <- c(labels, paste0("tau2_prop(", blocks, ")"), paste0("tau(", blocks, ")"), paste0("tau2(", blocks, ")"))
  }
  if (!is.null(a$cluster) && is.null(a$mv)) {
    labels <- c(labels, "tau(within)", "tau(between)", "tau2(within)", "tau2(between)")
  }
  if (p >= 2L && .mean_variance_anchor(a)) {
    labels <- c(labels, paste0("tau2_prop(", .sd_labels(plan), ")"),
                paste0("tau_mult(", .sd_labels(plan), ")"), paste0("tau2_mult(", .sd_labels(plan), ")"))
  }
  if (!is.null(a$scale)) labels <- c(labels, "log_tau_intercept", "exp(intercept)", "tau")
  if (length(a$mv$switches) && allocated) labels <- c(labels, "tau")
  tree_labels <- if (is.null(tree)) character() else names(tree$selectors)
  unique(c(labels, tree_labels, names(.component_fields(a)), .block_catalog(a), .rotation_labels(a), .correlation_aliases(plan),
           intersect(c("PET", "PEESE"), a$bias$kind)))
}

