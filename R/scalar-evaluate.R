# Resolve the whole owner or the whole scalar name. Substituting
# fragments would also rename predictors or levels containing that text.
.component_coordinate <- function(mv, label, public = FALSE) {
  map <- .canonical_component_map(mv)
  if (is.null(map) || !length(label)) return(label)
  plain <- .label_strip_mu(label)
  prefix <- if (identical(label, plain)) "" else "(mu) "
  # Resolve parent formula aliases (canonical "study/obs", "(study/obs)", legacy
  # "component 1" and "component_1") and nested owner-qualified leaf proportions
  # in both directions (internal <-> canonical public).
  if (length(mv$component_names)) {
    raw_parents <- as.character(mv$component_names)
    canon_parents <- .canonical_parent_names(mv)
    fields <- c("tau", "tau2", "tau2_prop")
    for (f in seq_along(raw_parents)) {
      raw_f <- raw_parents[f]
      canon_f <- canon_parents[f]
      target_f <- if (public) canon_f else raw_f
      src_aliases <- unique(c(
        if (public) raw_f else canon_f,
        paste0("(", canon_f, ")"),
        paste("component", f),
        paste0("component_", f)
      ))
      src_aliases <- setdiff(src_aliases[!is.na(src_aliases) & nzchar(src_aliases)], target_f)
      for (al in src_aliases) {
        if (startsWith(plain, paste0(al, ": "))) {
          plain <- paste0(target_f, ": ", substring(plain, nchar(al) + 3L))
          break
        }
        hit_f <- match(plain, paste0(fields, "(", al, ")"))
        if (!is.na(hit_f)) return(paste0(prefix, fields[hit_f], "(", target_f, ")"))
      }
      own_pref <- paste0(target_f, ": ")
      if (startsWith(plain, own_pref)) {
        rest <- substring(plain, nchar(own_pref) + 1L)
        sub_rows <- if ("owner" %in% names(map)) which(map$owner == f) else integer(0)
        for (j in sub_rows) {
          k <- as.character(map$key[j])
          pub <- as.character(map$label[j])
          short_pub <- if (startsWith(pub, own_pref)) substring(pub, nchar(own_pref) + 1L) else
            if (startsWith(pub, paste0(raw_f, ": "))) substring(pub, nchar(raw_f) + 3L) else pub
          leaf_target <- if (public) short_pub else k
          leaf_sources <- if (public) {
            unique(c(k, as.character(map$legacy_id[j]), as.character(map$legacy_label[j])))
          } else {
            unique(c(short_pub, pub, as.character(map$id[j]),
                     as.character(map$legacy_id[j]), as.character(map$legacy_label[j])))
          }
          leaf_sources <- setdiff(leaf_sources[!is.na(leaf_sources) & nzchar(leaf_sources)], leaf_target)
          for (al in leaf_sources) {
            if (identical(rest, paste0("tau2_prop(", al, ")"))) {
              return(paste0(prefix, own_pref, "tau2_prop(", leaf_target, ")"))
            }
          }
        }
      }
    }
  }
  for (j in seq_len(nrow(map))) {
    k <- as.character(map$key[j])
    pub <- as.character(map$label[j])
    source <- if (public) {
      unique(c(k, as.character(map$legacy_id[j]), as.character(map$legacy_label[j])))
    } else {
      unique(c(as.character(map$id[j]), pub, as.character(map$legacy_id[j]), as.character(map$legacy_label[j])))
    }
    target <- if (public) pub else k
    source <- setdiff(source[!is.na(source) & nzchar(source)], target)
    for (alias in source) {
      owner <- paste0(alias, ": ")
      if (startsWith(plain, owner)) {
        return(paste0(prefix, target, ": ", substring(plain, nchar(owner) + 1L)))
      }
      fields <- c("tau", "tau2", "tau2_prop")
      field <- match(plain, paste0(fields, "(", alias, ")"))
      if (!is.na(field)) return(paste0(prefix, fields[field], "(", target, ")"))
    }
  }
  paste0(prefix, plain)
}

# The sampled components of a mixture prior. An SD that a moderator supplies
# shares the components of the moderator.
# Model and estimand in .scalar_target().
.mixture_choice <- function(a, id, on = TRUE) {
  if (id == "tau" && !is.null(a$mv$shared_sd)) id <- a$mv$shared_sd
  if (identical(id, a$budget$id)) return(if (on) a$fit$total_component)
  a$fit$choices[[id]][[if (on) "on" else "off"]]
}

# A random slope can have the name of its block. Then tau(name) is the SD of
# the slope, as in summary(), and 'name: tau' the SD of the block.
.names_coefficient <- function(a, label) {
  sub("^tau2", "tau", label) %in% .sd_fields(a$mv$structure)
}

# The name of the SD of an only block in the tables.
.common_sd <- function(a, field = "tau") paste0(field, if (.mean_variance_anchor(a)) "_common")

# Otherwise tau(block) is the SD of the block, also when no table prints it.
.block_sd_label <- function(a, label) {
  if (is.null(a$component_scale) && length(a$mv$blocks) != 1L) return(label)
  if (label %in% .scalar_catalog(a) || .names_coefficient(a, label)) return(label)
  if (length(a$mv$blocks) == 1L && label %in% c("tau_common", "tau2_common") && .mean_variance_anchor(a)) {
    return(paste0(names(a$mv$blocks), ": ", label))
  }
  fields <- outer(names(a$mv$blocks), c("tau", "tau2"), function(block, field) paste0(field, "(", block, ")"))
  at <- match(label, fields)
  if (is.na(at)) return(label)
  block <- row(fields)[at]
  paste0(names(a$mv$blocks)[block], ": ", c("tau", "tau2")[col(fields)[at]])
}

# The total heterogeneity and the share of the moderators. The share is defined by
# models with heterogeneity.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Tests of the total heterogeneity and of the share of the moderators
#'
#' @section Model and estimand of the divided quantities:
#' In `.total_division()` let \eqn{T} be the total heterogeneity of the included moderators and
#' the random effects and \eqn{R^2=\sum_jV_j/T^2} the realized share of the included moderators.
#' \eqn{R^2} is defined if \eqn{T>0}. It is zero without a moderator.
#'
#' @section Derivation:
#' 1. \eqn{T} has a point at zero with probability one minus `total_inclusion` and
#'    the law of `BayesTools::bt_total_budget_total()` otherwise, which is `prior_heterogeneity`
#'    unless excluded moderators remove their shares.
#' 2. `BayesTools::bt_total_budget_share()` gives the law of \eqn{R^2} with an included
#'    moderator, and the probability of one given \eqn{T>0}. The point at zero has the rest.
#' 3. Pair each case with the draws of its models. Conditional tests keep models
#'    with \eqn{T>0} or with a moderator.
#'
#' @section What must not change:
#' Models without heterogeneity do not define the share and are not a zero share.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`
#'
#' @section Checks:
#' `tests/testthat/test-total-heterogeneity.R`
#'
#' @param a Analysis.
#' @param label `total_heterogeneity` or `R2`.
#' @return A target in the form of `.scalar_target()`.
#' @noRd
.division_target <- function(a, label) {
  budget <- a$budget
  states <- .division_states(a)
  on <- states[, budget$id]
  zero <- prior("point", list(0))
  if (label == "R2") {
    law <- BayesTools::bt_total_budget_share(budget)
    p <- law$weight
    open <- rowSums(states) > 1
    text <- "inclusion of a moderator"
    absent <- on & !open
  } else {
    law <- BayesTools::bt_total_budget_total(budget)
    p <- budget$total_inclusion
    open <- on
    text <- "inclusion of tau"
    absent <- !on
  }
  case <- .scalar_case(label, law, open, p)
  case$values <- .total_draws(a)[, label]
  case$division <- if (label == "R2") "R2" else "total"
  list(weights = setNames(1, label), gate = label, term = label, component = "random", power = 1L, offset = 0,
       cases = c(list(case), if (p < 1) list(.scalar_case(label, zero, absent, 1 - p, FALSE))), condition_text = if (p < 1) text)
}

# The prior of tau and the moderators depends on other parameters if these change
# the mean variance of the random effects.
.moves_unit <- function(a, ids) any(ids %in% a$budget$unit_variance$ids)

# Model and estimand in .share_loglik().
.division_density <- function(a, rows, draws) BayesTools::bt_total_budget_density(a$budget, draws, .division_states(a, rows))

# The likelihood of new log SDs that shares of ordered factors move, and the
# prior of tau and the moderators, whose unit variance depends on them
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Conditional density of a share that changes the scale regression
#'
#' @section Model and estimand of a moved share with a divided total:
#' A share of an ordered factor in the scale regression changes the slopes \eqn{\gamma} and
#' the SDs of the estimates. If `.total_division()` applies, it changes \eqn{c(\gamma)} and
#' so the prior of \eqn{(\beta,\tau)} given \eqn{\gamma} as well.
#'
#' @section Derivation:
#' 1. The posterior of the share given the other fitted parameters is proportional to its
#'    prior times the likelihood times \eqn{p(\beta,\tau\mid\gamma)}, which is
#'    `BayesTools::bt_total_budget_density()` at the unit variance of the new slopes.
#' 2. The new slopes solve \eqn{X\gamma=\log(\tau_i/\tau)}. The unit variance depends
#'    on \eqn{X\gamma} alone, so that any solution serves.
#'
#' @section What must not change:
#' Hold \eqn{\beta} and \eqn{\tau} fixed. The total heterogeneity then changes.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-total-heterogeneity.R`
#'
#' @param a Analysis.
#' @param rows Source draws.
#' @param location,tau New locations and SDs of the estimates.
#' @return Log density of each draw up to a constant.
#' @noRd
.share_loglik <- function(a, rows, location, tau) {
  value <- .conditional_loglik(a, rows, location, tau)
  ids <- intersect(a$scale$ids, a$budget$unit_variance$ids)
  if (!length(ids)) return(value)
  draws <- a$draws[rows, , drop = FALSE]
  use <- is.finite(value) & draws[, "tau"] > 0
  if (!any(use)) return(value)
  draws <- draws[use, , drop = FALSE]
  X <- a$scale$matrix[, ids, drop = FALSE]
  # The unit variance needs only the product with the design, so that any
  # coefficients of redundant columns do.
  slopes <- qr.coef(qr(X), t(log(tau[use, , drop = FALSE] / draws[, "tau"])))
  slopes[is.na(slopes)] <- 0
  draws[, ids] <- t(slopes)
  value[use] <- value[use] + .division_density(a, rows[use], draws)
  value
}

# Which moderators and whether the heterogeneity are part of the model of a draw
# Model and estimand in .division_target().
.division_states <- function(a, rows = TRUE) {
  states <- a$fit$events[rows, c(names(a$budget$terms), a$budget$id), drop = FALSE]
  states & states[, a$budget$id]
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Scalar test branches and their inclusion events
#'
#' Pairs each eligible prior state with the posterior rows that realize it.
#'
#' @section Model and estimand of a scalar branch:
#' For model state \eqn{j}, let \eqn{X_j} denote the named raw SD,
#' fraction, correlation, multiplier or bias slope. The test concerns
#' \eqn{wX_j^p} or \eqn{w\log X_j} in the population where it is
#' defined. Conditional tests also require inclusion of the final contrast,
#' except that a single model with spike-and-slab priors averages over
#' the spike under either setting (`.averages_spikes()`). For two
#' separately switched components let \eqn{T} be the
#' root SD, \eqn{U_1=1-\rho}, \eqn{U_2=\rho} and \eqn{G_k} their gates.
#' Component variance, realized total variance and realized fraction are
#' \deqn{V_k=G_k T^2 U_k,\qquad V=\sum_k V_k,\qquad P_k=V_k/V\quad(V>0).}
#'
#' @section Derivation:
#' 1. `.allocation_cases()`, `.block_target()` and `.axis_target()`
#'    supply structured branches. `.scale_target()` and
#'    `.scale_total_target()` give SDs at the fitted origin. Only the scale
#'    intercept moves to the original origin.
#'    Use `.projected_target()`, `.rotated_correlation()` or `.cpc_target()`
#'    for their respective covariance maps. Direct correlations retain
#'    only defined rows.
#' 2. With two separate gates of prior probabilities \eqn{\pi_k},
#'    a pattern has probability \eqn{\prod_k\pi_k^{G_k}(1-\pi_k)^{1-G_k}}.
#'    Intersect the sampled event masks in `rows`. A component SD
#'    conditions on its gate and the total on at least one open gate.
#'    For a fraction retain positive roots and at least one open gate,
#'    multiplying prior mass by `p_tau_pos`. A single survivor gives a
#'    structural zero or one. Conditional fractions require both gates.
#' 3. For an ungated coefficient with variance multiplier \eqn{d},
#'    share \eqn{U} and unmixed change of basis \eqn{b}, the SD is
#'    \eqn{|b|T\sqrt{dU}}. `multiplier` absorbs the constant factor.
#'    `.multiplier_cases()` omits the root SD itself. Keep multipliers
#'    defined when the root is absent. A mixed axis needs its fitted basis.
#' 4. `add` multiplies the gate probability by the root and allocation
#'    mixture probabilities and intersects `state` with the corresponding
#'    membership masks from `.mixture_choice()`. A separate allocation
#'    null remains a nuisance law for a component SD. Direct conditional
#'    allocation tests require its alternative. A PET or PEESE slope
#'    has the selected bias law on its own branch and a zero atom elsewhere.
#' 5. `.scalar_case()` folds deterministic factors into `slope` and
#'    `shift`. `.scalar_prior()` normalizes the state probabilities and
#'    `.scalar_projection()` uses the matching draws.
#' 6. With `.total_division()` the root SD is the remaining heterogeneity. `divided`
#'    lets `.divided_part()` give the prior of its parts.
#'
#' @section What must not change:
#' A closed gate can produce an atom or an undefined quantity depending
#' on the denominator. Preserve the distinction and the same eligibility
#' rule in the prior and posterior.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-hypothesis-allocations.R` and `tests/testthat/test-density.R`.
#' @noRd
.scalar_target <- function(a, label, standardized, component = "auto") {
  target <- .scalar_quantity(a, label, standardized, component)
  if (!is.null(target) && !is.null(a$budget$unit_variance)) target$divided <- list(budget = a$budget, model = a$model, nulls = a$nulls)
  target
}

# Model and estimand in .scalar_target().
.scalar_quantity <- function(a, label, standardized, component) {
  share <- .share_target(a, label, standardized, component)
  if (!is.null(share)) return(share)
  if (!is.null(a$budget) && label %in% c("total_heterogeneity", "R2")) {
    if (!component %in% c("auto", "random", "scale")) .invalid("The named quantity belongs to another component.")
    return(.division_target(a, label))
  }
  reference <- .scale_reference(a, label)
  # a predictor, which can have the name rho in a model without a correlation
  if (!is.null(reference) && reference$term != "intercept") return(NULL)
  if (is.null(reference)) label <- .component_coordinate(a$mv, label)
  if (!is.null(a$component_scale)) {
    cs_local <- .component_scale_local_target(a, label, standardized, component)
    if (!is.null(cs_local)) return(cs_local)
  }
  plain <- .label_strip_mu(label)
  tree <- .allocation_axis(a)
  if (!is.null(tree)) {
    key <- if (plain %in% c("tau", "tau2")) paste0(plain, "_total") else plain
    # tau2 is the square of tau with a scale formula. So is the total without multipliers and gates.
    if (!is.null(a$scale) && (plain == "tau2" ||
                              plain %in% c("tau_total", "tau2_total") && !length(a$mv$switches) && .total_is_root(a))) {
      return(.scale_total_target(a, plain, component))
    }
    if (key %in% names(tree$selectors) &&
        !(plain %in% c("tau", "tau2") && !(.tau_is_realized(a) || is.null(a$scale) && is.null(a$budget)))) {
      if (!component %in% c("auto", "random", if (plain %in% c("tau", "tau2")) "scale")) {
        .invalid("Use the random component for a variance allocation.")
      }
      return(.allocation_cases(a, tree, key))
    }
  }
  local <- .component_fields(a)[[plain]]
  if (!is.null(local)) return(.block_target(a, local, standardized, component))
  block <- .block_label(a, .block_sd_label(a, label))
  if (!is.null(block)) return(.block_target(a, block, standardized, component))
  if (startsWith(label, "(mu) ")) {
    ref_mu <- .parse_parameter_ref(label)
    plain <- ref_mu$field
    if (!is.null(ref_mu$owner) && (startsWith(plain, "tau") || startsWith(plain, "rho"))) {
      if (!ref_mu$owner %in% c("split", "allocation", a$mv$component_plan$labels)) {
        .invalid("Unknown random-effect owner.")
      }
      if (!ref_mu$key %in% c("tau_total", "tau2_total") &&
          !(ref_mu$key %in% c("tau_prop", "tau2_prop") && !is.null(ref_mu$arg))) {
        .invalid("Name a block for this coefficient.")
      }
      label <- plain
    } else {
      label <- .label_strip_mu(label)
    }
  }
  if (label == "(log_tau) intercept") label <- "log_tau_intercept"
  if (!is.null(a$component_scale)) {
    root <- .scale_reference(a, label)
    if (!is.null(root) && !length(root$root$axis_ids) && root$term == "intercept") {
      if (!component %in% c("scale", "auto")) .invalid("Use the scale component for an SD intercept.")
      return(.scale_target(a, root$key, standardized, root))
    }
  }
  if (label %in% c("tau", "tau_total", "tau2", "tau2_total") && length(a$mv$switches) &&
      !is.null(a$mv$component_plan) && is.null(.allocation_axis(a))) {
    .unsupported("The total across gated nested variance splits")
  }
  if (component %in% c("mods", "location") && label %in% .term_names(a)) return(NULL)
  if (!label %in% .scalar_catalog(a)) {
    root <- .component_total(a, label)
    if (is.null(root)) return(NULL)
    return(.scale_total_target(a, plain, component, root))
  }
  if (!is.null(a$scale)) {
    field <- .parse_parameter_ref(label)
    # the only random effect has the total SD
    sole <- length(a$mv$blocks) == 1L && identical(field$arg, names(a$mv$blocks)) && !.names_coefficient(a, label)
    if ((field$key %in% c("tau2", "tau_common", "tau2_common", "tau_total", "tau2_total") && is.null(field$arg) ||
         sole && field$key %in% c("tau", "tau2")) && !length(a$mv$switches)) {
      return(.scale_total_target(a, label, if (sole && component == "scale") "auto" else component))
    }
  }
  if (label %in% .rotation_labels(a)) {
    if (!component %in% c("auto", "random")) .invalid("Use the random component for a correlation.")
    if (!standardized) return(.rotated_correlation(a, label, FALSE))
    if (!is.null(a$mv$structure$cor_id)) return(NULL)
    label <- names(.cpc_labels(a$mv$structure))[1L]
  }
  if (!is.null(a$mv$structure)) {
    label <- .pair_label(a$mv$structure, label)
    if (.is_projected(a$mv$structure, label, standardized)) {
      if (!component %in% c("auto", "random")) .invalid("Use the random component for a correlation.")
      return(.projected_target(a, a$mv$structure, label, label, standardized))
    }
  }
  if (!is.null(a$scale) && label %in% c("tau", "log_tau_intercept", "exp(intercept)")) {
    if (!component %in% c("auto", "scale")) .invalid("The named quantity belongs to the scale model.")
    return(.scale_target(a, label, standardized))
  }
  ref <- .parse_parameter_ref(label)
  key <- ref$key
  argument <- if (is.null(ref$arg)) label else ref$arg
  component_type <- if (ref$family == "bias") "bias" else "random"
  if (!component %in% c("auto", component_type, if (key %in% c("tau","tau2")) "scale")) {
    .invalid("The named quantity belongs to another component.")
  }
  if (key == "rho") {
    plan <- a$mv$structure
    if (!is.null(plan$cor_id)) {
      id <- plan$cor_id
      rows <- .correlation_defined(a, id)
      if (is.null(rows)) rows <- rep(TRUE, nrow(a$draws))
      return(list(weights = setNames(1, label), gate = id, term = label, component = "random",
                  cases = list(.scalar_case(id, a$priors[[id]], rows, 1)), power = 1L, offset = 0))
    }
    return(.cpc_target(a, label, standardized))
  }
  if (length(a$mv$structure$axis_ids) && component_type == "random") {
    return(.axis_target(a, a$mv$structure, label, label, standardized))
  }
  power <- ref$power
  branches <- list()
  # The states of a primitive with a mixture prior
  components <- function(id, law, on) {
    if (!inherits(law, "bt_mixture")) return(list(list(law = law, rows = TRUE, probability = 1)))
    choice <- .mixture_choice(a, id, on)
    if (!length(choice) && !is.null(a$fit)) .invalid("Missing component membership.")
    lapply(seq_along(law$laws), function(k) list(law = law$laws[[k]], rows = choice == k, probability = law$probability[k]))
  }
  add <- function(id, law, rows, probability, include = TRUE, slope = 1, shift = 0, split = NULL) {
    # A separately gated allocation can have a nonzero null. It remains
    # a nuisance law for a component SD even when that SD is conditioned.
    direct <- identical(id, "rho") && identical(law, a$priors$rho)
    allocation <- identical(split$id, "rho")
    gated <- !is.null(a$nulls$rho) && (direct || allocation)
    for (on in if (gated) c(TRUE, FALSE) else TRUE) {
      given <- include && (!gated || !direct || on)
      if (gated) {
        selected <- if (on) a$priors$rho else a$nulls$rho
        if (allocation) split$law <- selected else law <- selected
        state <- rows & a$events[, "rho"] == on
        mass <- probability * if (on) a$model$inclusion[["rho"]] else 1 - a$model$inclusion[["rho"]]
      } else {
        state <- rows
        mass <- probability
      }
      for (x in components(id, law, if (gated && direct) on else include)) {
        for (u in if (allocation) components("rho", split$law, on) else list(list(rows = TRUE, probability = 1))) {
          part <- split
          if (allocation) part$law <- u$law
          branches[[length(branches) + 1L]] <<- .scalar_case(id, x$law, state & x$rows & u$rows,
            mass * x$probability * u$probability, given, slope, shift, part)
        }
      }
    }
  }
  all_rows <- if (is.null(a$draws)) logical() else rep(TRUE, nrow(a$draws))
  zero <- prior("point", list(0))
  gates <- a$mv$switches
  plan <- a$mv$structure
  blocks <- names(a$mv$blocks)
  share <- key == "tau2_prop"
  total <- key %in% c("tau_total", "tau2_total") || label %in% c("tau", "tau2")
  labels <- if (!is.null(plan)) .sd_labels(plan) else if (length(blocks)) blocks else c("within", "between")
  source <- if (!is.null(plan) && key %in% c("tau", "tau2") && !identical(label, key)) .sd_source(plan, label, standardized)
  j <- if (identical(label, key)) NA_integer_ else if (is.null(source)) match(argument, labels) else
    if (is.null(source$component)) NA_integer_ else source$component
  root <- a$priors$tau
  proportion <- NULL
  multiplier <- 1
  cond_text <- NULL
  if (component_type == "bias") {
    for (i in seq_along(a$bias$kind)) {
      selected <- a$bias$kind[i] == key
      add(key, if (selected) a$bias$branches[[i]]$law else zero,
          a$draws[, "bias_indicator"] == i, a$bias$prior[i], selected)
    }
  } else {
    if (!is.na(j) && !is.null(plan)) {
      if (!is.null(source)) multiplier <- source$multiplier
      if (.mean_variance_anchor(a)) {
        ids <- paste0("share", seq_len(length(labels) - 1L))
        alpha <- vapply(a$priors[ids], function(law) law$parameters$alpha, 0)
        alpha <- c(alpha, a$priors[[ids[length(ids)]]]$parameters$beta)
        proportion <- .allocation_share(list(ids = ids, alpha = alpha, order = seq_along(labels)), j)
        multiplier <- multiplier * sqrt(.allocation_multiplier(plan))
      }
    } else if (!is.na(j) && length(labels) == 2L && !is.null(a$priors$rho)) {
      proportion <- list(id = "rho", law = a$priors$rho, reverse = j == 1L)
    }
    if (length(gates) && !is.null(a$mv$component_plan)) .unsupported("A scalar projection of this allocation tree")
    if (length(gates)) {
      mass <- a$model$inclusion[gates]
      gate_ids <- unname(gates)
      p_tau_pos <- .law_positive_prob(root)
      tau_pos <- .tau_positive_event(a)
      tau_res <- p_tau_pos > 0 && p_tau_pos < 1
      if (share) {
        cond_text <- .gate_condition_text(a, gate_ids, matrix(TRUE, nrow = 1L, ncol = length(gate_ids)),
                                          tau_restricted = tau_res)
      } else if (total) {
        cond_text <- .gate_condition_text(a, gate_ids, rbind(c(TRUE, TRUE), c(TRUE, FALSE), c(FALSE, TRUE)))
      } else {
        cond_text <- .gate_condition_text(a, gate_ids[j], matrix(TRUE, nrow = 1L, ncol = 1L))
      }
      for (state in list(c(TRUE, TRUE), c(TRUE, FALSE), c(FALSE, TRUE), c(FALSE, FALSE))) {
        probability <- prod(ifelse(state, mass, 1 - mass))
        rows <- a$events[, gates[1L]] == state[1L] & a$events[, gates[2L]] == state[2L]
        if (share) {
          if (!any(state) || p_tau_pos <= 0) next
          s_rows <- rows & tau_pos
          s_prob <- probability * p_tau_pos
          if (all(state)) {
            add("rho", a$priors$rho, s_rows, s_prob, TRUE, if (j == 1L) -1 else 1, as.numeric(j == 1L))
          } else add("rho", prior("point", list(as.numeric(state[j]))), s_rows, s_prob, FALSE)
        } else if (total) {
          split <- if (sum(state) == 1L) list(id = "rho", law = a$priors$rho, reverse = state[1L])
          add("tau", if (any(state)) root else zero, rows, probability, any(state), split = split)
        } else {
          add("tau", if (state[j]) root else zero, rows, probability, state[j], split = proportion)
        }
      }
    } else if (share || endsWith(key, "_mult")) {
      if (share) {
        m_tau <- if ("tau" %in% names(a$model$inclusion)) a$model$inclusion[["tau"]] else 1
        p_on <- .law_positive_prob(a$priors$tau)
        p_off <- .law_positive_prob(a$nulls$tau)
        if (m_tau * p_on + (1 - m_tau) * p_off > 0) {
          rows <- .tau_positive_event(a)
          flip <- proportion$reverse
          add(proportion$id, proportion$law, rows, 1, TRUE, if (flip) -1 else 1, as.numeric(flip))
          if (!is.null(proportion$selected)) branches[[1L]]$allocation <- proportion
          tau_txt <- .tau_positive_text(a)
          if (!is.null(a$nulls$rho)) {
            cond_text <- if (is.null(tau_txt)) "inclusion of rho" else paste0(tau_txt, " and inclusion of rho")
          } else {
            cond_text <- tau_txt
          }
        }
      } else {
        # a single model has no inclusion to condition on
        event <- if (isFALSE(a$averaged)) all_rows else .heterogeneity_event(a)
        m <- if (isFALSE(a$averaged)) 1 else if (.heterogeneity_absent(a)) 0 else
          if ("tau" %in% names(a$model$inclusion)) a$model$inclusion[["tau"]] else 1
        branches <- .multiplier_cases(multiplier, proportion, event, m)
        if (m < 1) cond_text <- "inclusion of tau"
      }
    } else {
      m <- a$model$inclusion[["tau"]]
      if (m < 1) cond_text <- "inclusion of tau"
      add("tau", root, a$events[, "tau"], m, slope = multiplier, split = proportion)
      if (m < 1) add("tau", a$nulls$tau, if (!is.null(a$events)) !a$events[, "tau"], 1 - m, FALSE,
                     slope = multiplier, split = proportion)
    }
  }
  if (!is.null(source) && is.null(source$component)) {
    branches <- .converted_cases(branches, a, 1L, plan, source$quantity, .projected_values(a, 1L, sub("^tau2", "tau", label), standardized))
  }
  pub_gate <- if (component_type == "random" && !is.null(a$mv)) .component_coordinate(a$mv, label, public = TRUE) else label
  list(weights = setNames(1, label), gate = pub_gate, term = label, component = component_type,
       cases = branches, power = power, offset = 0, condition_text = cond_text)
}

# Model and estimand in .scalar_probability().
.split_law <- function(split, at) {
  BayesTools::bt_law_probability(split$law, at, if (split$reverse) -1 else 1, as.numeric(split$reverse))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Realized fraction of retained variance
#'
#' @section Model and estimand of the sampled share:
#' For selected indices \eqn{S} and remaining eligible indices \eqn{O},
#' the share is \eqn{U=W_S/(W_S+W_O)}, where \eqn{W_A=\sum_{i\in A}W_i}
#' and the retained total is positive.
#'
#' @section Derivation:
#' Sum squared independent SDs or the weights from `.stick_weights()`
#' in `left` and `right`, then divide `left` by their sum. For a single
#' fraction use the draw or its complement, as in `.allocation_share()`.
#'
#' @section What must not change:
#' Excluded siblings contribute to neither sum.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-density.R`.
#' @noRd
.split_values <- function(split, draws) {
  if (!is.null(split$selected)) {
    weights <- if (isTRUE(split$independent)) draws[, split$id, drop = FALSE]^2 else .stick_weights(draws, split$id)
    left <- rowSums(weights[, split$selected, drop = FALSE])
    right <- rowSums(weights[, split$other, drop = FALSE])
    return(left / (left + right))
  }
  u <- draws[, split$id]
  if (split$reverse) 1 - u else u
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Inverse moment of a positive root
#'
#' @section Model and estimand of an inverse root moment:
#' For \eqn{R} with declared density \eqn{f} on \eqn{[l,h]} and
#' positive \eqn{T=b+kR}, the requested finite moment is
#' \deqn{\mathrm E[T^{-p}]=\int_l^h f(r)(b+kr)^{-p}\,dr.}
#'
#' @section Derivation:
#' Use `BayesTools::bt_log_density()` at `r` minus `power` times
#' \eqn{\log T} in the exponent. For infinite upper support put
#' \eqn{r=l+s u/(1-u)} with `unit` \eqn{s} the positive finite median
#' from `BayesTools::bt_quantile()` or one. Then
#' \eqn{dr=s\,du/(1-u)^2} on the unit interval.
#'
#' @section What must not change:
#' Apply the inverse power to the full affine root, including its offset.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-scalar-tests.R`.
#' @noRd
.law_inv_moment <- function(law, power, slope = 1, shift = 0) {
  # Evaluate E[(shift + slope * R)^(-power)] for a positive affine root.
  lo <- law$lower
  hi <- law$upper
  if (is.finite(hi)) {
    f <- function(r) {
      t_val <- shift + slope * r
      ifelse(t_val > 0, exp(BayesTools::bt_log_density(law, r) - power * log(t_val)), 0)
    }
    return(stats::integrate(f, lo, hi, rel.tol = 1e-8, abs.tol = 1e-12, subdivisions = 500L)$value)
  }
  unit <- BayesTools::bt_quantile(law, 0.5)
  if (!is.finite(unit) || unit <= 0) unit <- 1
  g <- function(u) {
    r <- lo + unit * u / (1 - u)
    jac <- unit / (1 - u)^2
    t_val <- shift + slope * r
    ifelse(t_val > 0, exp(BayesTools::bt_log_density(law, r) - power * log(t_val)) * jac, 0)
  }
  stats::integrate(g, 0, 1, rel.tol = 1e-8, abs.tol = 1e-12, subdivisions = 500L)$value
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Right limit of a variance density
#'
#' @section Model and estimand of the variance ordinate at zero:
#' For nonnegative \eqn{T} with density \eqn{f(t)\sim Ct^{a-1}},
#' return the continuous density of \eqn{V=(sT)^2} at zero from above,
#' where `scale` \eqn{s>0}.
#'
#' @section Derivation:
#' For \eqn{v>0} the inverse is \eqn{\sqrt v/s}, so
#' \deqn{f_V(v)=\frac{f(\sqrt v/s)}{2s\sqrt v}\sim\frac{C}{2s^a}v^{a/2-1}.}
#' `BayesTools::bt_zero_order()` below two gives infinity and above two gives
#' zero. At two, `slope` approximates \eqn{C} by
#' \eqn{f(\epsilon)/\epsilon} with \eqn{\epsilon=\min(10^{-8},10^{-4}h)}
#' for upper bound \eqn{h}, using `BayesTools::bt_log_density()`. The density of a
#' coordinate of a divided total averages over simulated multiples, which do not
#' resolve this \eqn{\epsilon}. Use its 1\% quantile there, also if the order of a
#' simulated multiple is not known. One plus the slope of \eqn{\log f(t)} in
#' \eqn{\log t} from there to the 5\% quantile gives the order within the range of a
#' plot. An order below 1.25, or one that doubles do not resolve, counts as a pole and an
#' order above 2.75 as a limit of zero. Two factors of
#' order two give a density that grows with \eqn{\log(1/v)}, for which the value is finite
#' too. It is for displays only, since tests refuse a coordinate of a divided total at zero.
#'
#' @section What must not change:
#' Use the one-sided limit before evaluating the singular derivative.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/density-m10-variance.wl` and `tests/testthat/test-maths-scalar-tests.R`.
#' @noRd
.law_variance_zero_density <- function(law, scale = 1) {
  # Density of V = (scale * T)^2 at v = 0+, i.e. lim_{x -> 0+} f_T(x / scale) / (2 * scale * x).
  order <- BayesTools::bt_zero_order(law)
  if (order < 2) return(Inf)
  divided <- inherits(law, "budget_law")
  known <- !divided || all(vapply(law$fractions, inherits, NA, "bt_law"))
  if (law$lower > 0 || order > 2 && known) return(0)
  eps <- if (divided) c(BayesTools::bt_quantile(law, .01), BayesTools::bt_quantile(law, .05)) else min(1e-8, 1e-4 * law$upper)
  slope <- BayesTools::bt_log_density(law, eps) - log(eps)
  if (divided) {
    local <- 2 + diff(slope) / diff(log(eps))
    if (!is.finite(local) || local < 1.25) return(Inf)
    if (local > 2.75) return(0)
  }
  exp(slope[1L]) / (2 * scale^2)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Leading power and coefficient of a share near zero
#'
#' @section Model and estimand of a leading share:
#' For a share \eqn{U}, or \eqn{1-U} if reversed, with \eqn{f(u)\sim Cu^{a-1}} as
#' \eqn{u\downarrow0}, return \eqn{a} and \eqn{C}.
#'
#' @section Derivation:
#' 1. `BayesTools::bt_zero_order()` gives \eqn{a} for a share that is not reversed. For
#'    reversed shares expand \eqn{f(1-u)} at zero, using the second Beta shape, a
#'    moment zero at one, or the faster decay of an inverse-moment prior located at one.
#' 2. With original Beta shapes \eqn{a,b}, or forward Gamma shape and rate \eqn{a,r},
#'    the respective leading constants recovered at interior `x0` are
#'    \deqn{C_{\rm B}=\frac{f(x_0)}{x_0^{a-1}(1-x_0)^{b-1}},\qquad C_{\rm G}=\frac{f(x_0)e^{rx_0}}{x_0^{a-1}}.}
#'    These retain the truncation constant. For a forward beta-prime
#'    share of scale \eqn{s}, divide the truncated density by
#'    \eqn{x_0^{a-1}(1+x_0/s)^{-a-b}} to obtain \eqn{C}.
#' 3. The fallback returns zero for the other orders above one.
#'
#' @section What must not change:
#' Order and leading coefficient are distinct. A zero placeholder for
#' the coefficient cannot establish a zero limit when the transformed
#' order is one.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-astra-final-fixes.R` and `tests/testthat/test-maths-scalar-tests.R`.
#'
#' @param split A share with its law and direction.
#' @return `order` and `coeff`.
#' @noRd
.split_zero_asymptotic <- function(split) {
  law <- split$law
  rev_flag <- isTRUE(split$reverse)
  if (!rev_flag) {
    if (law$lower > 0) return(list(order = Inf, coeff = 0))
    if (law$distribution == "beta") {
      a <- law$parameters$alpha
      b <- law$parameters$beta
      x0 <- min(0.5, 0.5 * law$upper)
      log_c <- BayesTools::bt_log_density(law, x0) - (a - 1) * log(x0) - (b - 1) * log1p(-x0)
      return(list(order = a, coeff = exp(log_c)))
    }
    if (law$distribution == "gamma") {
      a <- law$parameters$shape
      r <- law$parameters$rate
      x0 <- min(0.5, 0.5 * law$upper)
      log_c <- BayesTools::bt_log_density(law, x0) - (a - 1) * log(x0) + r * x0
      return(list(order = a, coeff = exp(log_c)))
    }
    if (law$distribution == "betaprime") {
      a <- law$parameters$alpha
      x0 <- min(0.5, 0.5 * law$upper)
      log_c <- BayesTools::bt_log_density(law, x0) - (a - 1) * log(x0) +
        (a + law$parameters$beta) * log1p(x0 / law$parameters$scale)
      return(list(order = a, coeff = exp(log_c)))
    }
    ord <- BayesTools::bt_zero_order(law)
    if (ord == 1) return(list(order = 1, coeff = exp(BayesTools::bt_log_density(law, 0))))
    return(list(order = ord, coeff = 0))
  }
  if (law$upper < 1) return(list(order = Inf, coeff = 0))
  if (law$distribution == "beta") {
    a <- law$parameters$alpha
    b <- law$parameters$beta
    x0 <- max(0.5, 0.5 * (law$lower + 1))
    log_c <- BayesTools::bt_log_density(law, x0) - (a - 1) * log(x0) - (b - 1) * log1p(-x0)
    return(list(order = b, coeff = exp(log_c)))
  }
  if (law$distribution == "moment" && law$parameters$location == 1) {
    return(list(order = 2 * law$parameters$order + 1, coeff = 0))
  }
  if (law$distribution == "invmoment" && law$parameters$location == 1) return(list(order = Inf, coeff = 0))
  list(order = 1, coeff = exp(BayesTools::bt_log_density(law, 1)))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Density at zero after a variance split
#'
#' Handles fixed and continuous roots and both units of heterogeneity.
#'
#' @section Model and estimand of a split endpoint:
#' For independent nonnegative root \eqn{T} and oriented share \eqn{U},
#' let \eqn{Y=T^p U^{p/2}}, with `power` \eqn{p=1} for SD and
#' \eqn{p=2} for variance. Seek \eqn{f_Y(0+)} in a continuous prior
#' branch. Let the root and share have orders \eqn{a_T,\alpha} as
#' in `BayesTools::bt_zero_order()`, and share coefficient \eqn{C_U}.
#'
#' @section Derivation:
#' 1. With fixed root \eqn{k>0}, substitute \eqn{u=y^{2/p}/k^2} to obtain
#'    \deqn{f_Y(y)\sim(2/p)C_U k^{-2\alpha}y^{2\alpha/p-1}.}
#'    A finite nonzero limit requires \eqn{2\alpha=p}, giving
#'    \eqn{2C_U/k} or \eqn{C_U/k^2}. A share bounded away from zero
#'    gives zero in this fixed-root case.
#' 2. For \eqn{T=kR} set \eqn{A=T^p}, \eqn{B=U^{p/2}}. Conditional
#'    scaling gives \eqn{f_Y(y)=\int f_A(y/b)f_B(b)\,db/b}.
#'    The orders are \eqn{a_T/p} and \eqn{2\alpha/p}. A unique order
#'    one below the other gives the density of that factor at zero
#'    times the inverse moment of the other:
#'    \deqn{f_A(0+)\mathrm E[U^{-p/2}]\quad\text{or}\quad (2/p)C_U\mathrm E[T^{-p}].}
#'    Use `.law_variance_zero_density()` for the squared root and
#'    `.law_inv_moment()` for the inverse moment of `law` before
#'    dividing by \eqn{k^p}. For other orders see
#'    `.multi_split_zero_density()`.
#' 3. For a full oriented Beta law with shapes \eqn{a,b}, absorbing
#'    \eqn{u^{-q}} into the density gives
#'    \eqn{\mathrm B(a-q,b)/\mathrm B(a,b)} for \eqn{a>q}.
#'    Otherwise integrate `.split_law()` times the inverse power over
#'    the oriented limits. At lower bound zero for SD, substitute
#'    \eqn{u=h t^2}, giving \eqn{du/\sqrt u=2\sqrt h\,dt}.
#'
#' @section What must not change:
#' Reverse the Beta shapes for a complement. A zero atom belongs to
#' a separate branch. Never multiply a zero endpoint density by a
#' divergent inverse moment to infer the limit.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-scalar-tests.R` and `tests/testthat/test-astra-final-fixes.R`.
#' @noRd
.split_zero_density <- function(state, power = 1L) {
  split <- state$split
  law <- state$law
  k <- if (state$slope == 0) state$shift else state$slope
  limits <- if (split$reverse) 1 - c(split$law$upper, split$law$lower) else c(split$law$lower, split$law$upper)
  if (limits[1L] > 0) {
    if (state$slope == 0) return(0)
    if (power == 1L) {
      f0 <- exp(BayesTools::bt_log_density(law, 0))
      if (f0 == 0) return(0)
      eu <- stats::integrate(function(u) .split_law(split, u)$density / sqrt(u),
                             limits[1L], limits[2L], rel.tol = 1e-8, abs.tol = 1e-12)$value
      return(f0 * eu / k)
    }
    fv0 <- .law_variance_zero_density(law, k)
    if (fv0 == 0 || is.infinite(fv0)) return(fv0)
    eu <- stats::integrate(function(u) .split_law(split, u)$density / u,
                           limits[1L], limits[2L], rel.tol = 1e-8, abs.tol = 1e-12)$value
    return(fv0 * eu)
  }
  asymp <- .split_zero_asymptotic(split)
  alpha <- asymp$order
  coeff <- asymp$coeff
  if (state$slope == 0) {
    # Fixed positive root T = k: Y = k * sqrt(U), V = Y^2 = k^2 * U.
    if (power == 2L) {
      if (alpha < 1) return(Inf)
      if (alpha > 1) return(0)
      return(coeff / k^2)
    }
    if (alpha < 0.5) return(Inf)
    if (alpha > 0.5) return(0)
    return(2 * coeff / k)
  }
  a_T <- BayesTools::bt_zero_order(law)
  if (power == 1L) {
    lead <- min(a_T, 2 * alpha)
    if (lead < 1) return(Inf)
    if (lead > 1) return(0)
    if (a_T == 1 && 2 * alpha == 1) return(Inf)
    if (2 * alpha == 1) {
      return(2 * coeff * .law_inv_moment(law, 1) / k)
    }
    f0 <- exp(BayesTools::bt_log_density(law, 0))
    eu <- if (split$law$distribution == "beta" && limits[2L] == 1) {
      shape <- split$law$parameters
      if (split$reverse) shape <- rev(shape)
      exp(lbeta(shape[[1L]] - 0.5, shape[[2L]]) - lbeta(shape[[1L]], shape[[2L]]))
    } else {
      stats::integrate(function(t) {
        u <- limits[2L] * t^2
        2 * sqrt(limits[2L]) * .split_law(split, u)$density
      }, 0, 1, rel.tol = 1e-8, abs.tol = 1e-12)$value
    }
    return(f0 * eu / k)
  }
  lead <- min(a_T / 2, alpha)
  if (lead < 1) return(Inf)
  if (lead > 1) return(0)
  if (a_T == 2 && alpha == 1) return(Inf)
  if (alpha == 1) {
    return(coeff * .law_inv_moment(law, 2) / k^2)
  }
  fv0 <- .law_variance_zero_density(law, k)
  eu <- if (split$law$distribution == "beta" && limits[2L] == 1) {
    shape <- split$law$parameters
    if (split$reverse) shape <- rev(shape)
    exp(lbeta(shape[[1L]] - 1, shape[[2L]]) - lbeta(shape[[1L]], shape[[2L]]))
  } else {
    stats::integrate(function(u) .split_law(split, u)$density / u,
                     0, limits[2L], rel.tol = 1e-8, abs.tol = 1e-12)$value
  }
  fv0 * eu
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Zero limit along a nested variance path
#'
#' Combines independent fractions without duplicating an ancestor.
#'
#' @section Model and estimand of a product endpoint:
#' In one continuous prior branch the reported size is
#' \eqn{Y=T^p\prod_j U_j^{p/2}} for independent oriented fractions
#' and independent positive root \eqn{T=b+kR} or fixed \eqn{T>0}.
#' Return the right density limit at zero for SD or variance.
#'
#' @section Derivation:
#' 1. As in `.split_zero_density()`, `exps` contains \eqn{a_T/p}
#'    and \eqn{2\alpha_j/p}. A fixed positive root has infinite order.
#'    At a regular affine zero \eqn{r_0=-b/k} the root density is
#'    \eqn{f_R(r_0)/|k|}, with order one.
#' 2. For two factors of orders \eqn{a,b}, the near-zero part of the
#'    product integral is proportional to
#'    \eqn{y^{a-1}\int_{y/\epsilon}^{\epsilon}u^{b-a-1}\,du}.
#'    For unequal orders the smaller power dominates. Equality adds
#'    a logarithm. Repeating gives order `lead`, the minimum, with
#'    a log factor of degree `mult` minus one for a repeated minimum.
#'    Return infinity below one or at a repeated one, and zero above one.
#' 3. For unique order one, condition on every other factor. Their
#'    reciprocal moments exist. Independence gives, with \eqn{F_m}
#'    the leading factor,
#'    \deqn{f_Y(0+)=f_{F_m}(0+)\prod_{j\ne m}\mathrm E[F_j^{-1}].}
#'    Use the root limit or \eqn{(2/p)C_m} for the leading share.
#'    `inv_moment_split` uses the Beta ratio or integrates the oriented
#'    density against \eqn{u^{-p/2}}. Use `.law_inv_moment()` for a
#'    moving nonleading root or \eqn{T^{-p}} for a fixed one.
#'
#' @section What must not change:
#' A tied order one gives a divergent density. Preserve the distinction
#' between a fixed root and a random root with positive lower support.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/density-scalar-tests.wl`, `tests/testthat/test-maths-scalar-tests.R`
#' and `tests/testthat/test-milestone6-allocations.R`.
#' @noRd
.multi_split_zero_density <- function(state, power = 1L) {
  splits <- c(list(state$split, state$secondary), state$additional)
  asymps <- lapply(splits, .split_zero_asymptotic)
  alphas <- vapply(asymps, function(x) x$order, 0)
  coeffs <- vapply(asymps, function(x) x$coeff, 0)
  k <- if (state$slope == 0) state$shift else abs(state$slope)
  a_T <- if (state$slope == 0) {
    Inf
  } else if (state$shift == 0) {
    BayesTools::bt_zero_order(state$law)
  } else {
    r0 <- -state$shift / state$slope
    if (r0 < state$law$lower || r0 > state$law$upper) Inf
    else if (is.finite(BayesTools::bt_log_density(state$law, r0))) 1 else Inf
  }
  inv_moment_split <- function(sp, p) {
    limits <- if (isTRUE(sp$reverse)) 1 - c(sp$law$upper, sp$law$lower) else c(sp$law$lower, sp$law$upper)
    if (sp$law$distribution == "beta" && limits[1L] == 0 && limits[2L] == 1) {
      sh <- sp$law$parameters
      if (isTRUE(sp$reverse)) sh <- rev(sh)
      return(exp(lbeta(sh[[1L]] - p, sh[[2L]]) - lbeta(sh[[1L]], sh[[2L]])))
    }
    stats::integrate(function(u) .split_law(sp, u)$density * u^(-p),
                     limits[1L], limits[2L], rel.tol = 1e-8, abs.tol = 1e-12)$value
  }
  if (power == 2L) {
    exps <- c(a_T / 2, alphas)
    lead <- min(exps)
    mult <- sum(abs(exps - lead) <= 1e-12)
    if (lead < 1 || (lead == 1 && mult > 1L)) return(Inf)
    if (lead > 1) return(0)
    if (abs(a_T / 2 - 1) <= 1e-12) {
      fv0 <- .law_variance_zero_density(state$law, k)
      return(fv0 * prod(vapply(splits, inv_moment_split, 0, p = 1)))
    }
    m <- which.min(alphas)
    t_inv2 <- if (state$slope == 0) 1 / k^2 else .law_inv_moment(state$law, 2, state$slope, state$shift)
    others <- if (length(splits) > 1L) prod(vapply(splits[-m], inv_moment_split, 0, p = 1)) else 1
    return(coeffs[m] * t_inv2 * others)
  }
  exps <- c(a_T, 2 * alphas)
  lead <- min(exps)
  mult <- sum(abs(exps - lead) <= 1e-12)
  if (lead < 1 || (lead == 1 && mult > 1L)) return(Inf)
  if (lead > 1) return(0)
  if (abs(a_T - 1) <= 1e-12) {
    f0 <- if (state$shift == 0) exp(BayesTools::bt_log_density(state$law, 0)) else {
      exp(BayesTools::bt_log_density(state$law, -state$shift / state$slope))
    }
    return((f0 / k) * prod(vapply(splits, inv_moment_split, 0, p = 0.5)))
  }
  m <- which.min(alphas)
  t_inv1 <- if (state$slope == 0) 1 / k else .law_inv_moment(state$law, 1, state$slope, state$shift)
  others <- if (length(splits) > 1L) prod(vapply(splits[-m], inv_moment_split, 0, p = 0.5)) else 1
  2 * coeffs[m] * t_inv1 * others
}

# Work on the SD scale even when reporting a variance. A positive point
# has the same BF on either scale, with a Jacobian on both densities.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior density and strict tails within a scalar branch
#'
#' Evaluates the raw coordinate before the reporting transformation.
#'
#' @section Model and estimand of a scalar prior component:
#' For raw value \eqn{X} and threshold `at` \eqn{x}, return the requested
#' continuous density and probabilities \eqn{\Pr(X<x)}, \eqn{\Pr(X>x)}
#' and \eqn{\Pr(X=x)}. For an allocated SD, \eqn{X=T\sqrt U} where
#' the oriented share \eqn{U} is independent of root \eqn{T}.
#'
#' @section Derivation:
#' 1. A fixed value supplies three indicators and zero density.
#'    `BayesTools::bt_law_probability()` takes a primitive law,
#'    threshold, slope and shift for affine coordinates. `.split_law()`
#'    uses slope and shift \eqn{(-1,1)} for complements. Pairwise
#'    correlations use the marginal law from `.cpc_target()` with
#'    \eqn{(2,-1)}. `.projected_probability()`, `.rotation_probability()`
#'    and `.scale_probability()` handle their distinct joint maps.
#' 2. For fixed \eqn{T=k>0} and positive \eqn{x}, compare the share
#'    to \eqn{(x/k)^2} and multiply its density by \eqn{2x/k^2}.
#'    For \eqn{T=kR} continuous, condition on \eqn{U=u}. With
#'    \eqn{s=k\sqrt u} this yields
#'    \deqn{\Pr(X<x)=\int F_R(x/s)f_U(u)\,du,\qquad f_X(x)=\int f_R(x/s) f_U(u)\,du/s.}
#'    Substitute the upper tail for `above`. `moment` integrates each
#'    quantity between `cuts` at the oriented limits and interior
#'    \eqn{(x/(kr))^2} for root-law endpoints \eqn{r}. Zero uses
#'    `.split_zero_density()`.
#' 3. `.beta_product_probability()` handles eligible Beta products.
#'    Remaining nested cases use `.deep_probability()` or for two
#'    shares and a fixed root `.secondary_probability()`.
#'
#' @section What must not change:
#' Only densities acquire the inverse derivative. Keep strict tails
#' separate from exact equality, including at the support boundaries.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-scalar-tests.R` and `tests/testthat/test-milestone6-allocations.R`.
#' @noRd
.scalar_probability <- function(state, at, need = "all") {
  state <- .normalize_scalar_branch(state)
  switch(state$kind,
    projected = return(.projected_probability(state$projected$info, at)),
    rotation = return(.rotation_probability(state, at)),
    correlation = return(BayesTools::bt_law_probability(state$correlation$marginal, at, 2, -1)),
    scale_shift = return(.scale_probability(state, at, need = need)),
    fixed = return(list(density = 0, below = as.numeric(state$shift < at),
                        above = as.numeric(state$shift > at), atom = as.numeric(state$shift == at))),
    multi_split = {
      parts <- c(list(state$split, state$secondary), state$additional)
      shapes <- .extract_beta_shapes(parts)
      if (!is.null(shapes)) return(.beta_product_probability(state, shapes, at, need = need))
      if (length(state$additional) || state$slope != 0) {
        return(.deep_probability(state, at, need = need))
      }
      return(.secondary_probability(state, at))
    },
    direct = return(BayesTools::bt_law_probability(state$law, at, state$slope, state$shift)),
    single_split = NULL
  )
  split <- state$split
  if (at < 0) return(list(density = 0, below = 0, above = 1, atom = 0))
  if (state$slope == 0) {
    if (at == 0) {
      return(list(density = .split_zero_density(state, 1L), below = 0, above = 1, atom = 0))
    }
    value <- (at / state$shift)^2
    p <- .split_law(split, value)
    p$density <- p$density * 2 * at / state$shift^2
    return(p)
  }
  shapes <- .extract_beta_shapes(list(split))
  if (!is.null(shapes)) return(.beta_product_probability(state, shapes, at, need = need))
  # Conditional on U, Y = k * T * sqrt(U). Split at the points where
  # support changes so a truncated SD has exact zero tail contributions.
  law <- state$law
  k <- state$slope
  limits <- if (split$reverse) 1 - c(split$law$upper, split$law$lower) else c(split$law$lower, split$law$upper)
  if (at >= k * law$upper * sqrt(limits[2L]) && is.finite(law$upper)) {
    return(list(density = 0, below = 1, above = 0, atom = 0))
  }
  if (at == 0) {
    return(list(density = .split_zero_density(state, 1L), below = 0, above = 1, atom = 0))
  }
  edges <- (at / (k * c(law$upper, law$lower)))^2
  if (law$lower == 0) edges[2L] <- Inf
  cuts <- sort(unique(c(limits, edges[edges > limits[1L] & edges < limits[2L]])))
  moment <- function(what) {
    f <- function(u) {
      weight <- .split_law(split, u)$density
      sd <- k * sqrt(u)
      p <- BayesTools::bt_law_probability(law, at / sd)
      if (what == "density") weight * p$density / sd else weight * p[[what]]
    }
    sum(vapply(seq_len(length(cuts) - 1L), function(i) {
      tryCatch(stats::integrate(f, cuts[i], cuts[i + 1L], rel.tol = 1e-7, abs.tol = 1e-11)$value,
               error = function(e) .density_stop("The allocated prior integral could not be resolved.", kind = "method"))
    }, 0))
  }
  list(density = moment("density"), below = moment("below"), above = moment("above"), atom = 0)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior law on the reported test scale
#'
#' Averages the transformed laws of the eligible states.
#'
#' @section Model and estimand of the reported prior:
#' For state \eqn{j} with probability \eqn{\pi_j} and raw value \eqn{X_j},
#' the tested variable is \eqn{Y=w g(X_j)} for nonzero \eqn{w} and
#' identity, square on nonnegative SDs or logarithm on positive SDs.
#' Conditional on eligible states \eqn{E}, `need = "all"` returns the
#' continuous density, strict tails and atom at `threshold` \eqn{t}.
#' With `"density"` or `"probability"`, use only the requested density
#' or tails and the atom. Other fields can be zero placeholders.
#'
#' @section Derivation:
#' 1. `.scalar_prior_cases()` expands model and slope mixtures.
#'    For a deterministic raw point evaluate `.scalar_forward_value()`
#'    and align it to the comparison boundary with `BayesTools::bt_on_bounds()`.
#' 2. Otherwise set \eqn{z=t/w} and call `.scalar_probability()` at
#'    \eqn{x=g^{-1}(z)}. For identity, log and square respectively
#'    the inverse derivatives in absolute value are
#'    \deqn{\left|\frac{dx}{dt}\right|=\frac{1}{|w|},\qquad \frac{\exp(z)}{|w|},\qquad \frac{1}{2|w|\sqrt z}\quad(z>0\ \text{for square}).}
#'    Multiply the density only. At variance zero use the right
#'    limit from `.law_variance_zero_density()`, `.split_zero_density()`
#'    or `.multi_split_zero_density()` as applicable. For \eqn{X=T e^S}
#'    with independent \eqn{S\sim N(\mu,\sigma^2)}, conditioning on
#'    \eqn{S} gives \eqn{f_{X^2}(0+)=f_{T^2}(0+)e^{-2\mu+2\sigma^2}}
#'    by averaging the inverse scale \eqn{e^{-2S}}. The SD density
#'    alone does not determine this limit, because it is zero for a
#'    root of order two, whose variance density is finite.
#'    Exchange strict tails for \eqn{w<0}.
#' 3. For each output \eqn{A}, multiply the corresponding row of `values`
#'    by the normalized `probability` vector:
#'    \deqn{A(t\mid E)=\frac{\sum_{j\in E}\pi_j A_j(t)}{\sum_{j\in E}\pi_j}.}
#'
#' @section What must not change:
#' Mix transformed atoms by probability. The same event and reporting
#' units must enter `.scalar_projection()` and `.point_evidence()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-scalar-tests.R` and `tests/testthat/test-density.R`.
#' @noRd
.scalar_prior <- function(target, threshold, conditional, need = "all") {
  w <- unname(target$weights[1L])
  y <- threshold / w
  if (isTRUE(target$logged)) y <- exp(y)
  branches <- .scalar_prior_cases(target, conditional, expand_scale_shift = TRUE)
  if (y == 0 && need != "probability") .refuse_converted_zero(branches, target$term)
  probability <- vapply(branches, function(x) x$probability, 0)
  values <- vapply(branches, function(s) {
    raw_val <- .scalar_raw_point_value(s)
    if (!is.null(raw_val)) {
      out_val <- BayesTools::bt_on_bounds(.scalar_forward_value(raw_val, target), threshold)
      return(c(density = 0, below = as.numeric(out_val < threshold),
               above = as.numeric(out_val > threshold), atom = as.numeric(out_val == threshold)))
    }
    x <- if (target$power == 2L && y >= 0) sqrt(y) else y
    p <- .scalar_probability(s, x, need = need)
    if (isTRUE(target$logged)) p$density <- p$density * y
    if (target$power == 2L && y >= 0) {
      if (y == 0 && !s$fixed) {
        p$density <- switch(s$kind,
          single_split = .split_zero_density(s, 2L),
          multi_split = .multi_split_zero_density(s, 2L),
          direct = if (s$shift == 0 && s$slope > 0) {
            .law_variance_zero_density(s$law, s$slope)
          } else if (p$density > 0) Inf else p$density,
          scale_shift = {
            mix <- s$scale_shift$prior
            .law_variance_zero_density(s$law) * sum(mix$probability * exp(2 * (mix$sd^2 - mix$mean)))
          },
          if (p$density > 0) Inf else p$density
        )
      }
      if (y > 0) p$density <- p$density / (2 * x)
    }
    c(density = unname(p$density) / abs(w), below = if (w > 0) p$below else p$above,
      above = if (w > 0) p$above else p$below, atom = p$atom)
  }, c(density = 0, below = 0, above = 0, atom = 0))
  as.list(drop(values %*% (probability / sum(probability))))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior draws of a reported scalar
#'
#' Preserves the source rows and identifies structural atoms.
#'
#' @section Model and estimand of a scalar posterior projection:
#' Given the state event of `.scalar_target()`, the empirical posterior
#' of \eqn{Y=w g(X)} assigns equal mass to each retained draw. Here
#' \eqn{g} is identity, square or logarithm and \eqn{X} is the raw
#' branch quantity before reporting.
#'
#' @section Derivation:
#' 1. `.scalar_case_set()` selects eligible branches. Take their disjoint
#'    union in `keep` and retain the original branch `index`. A direct
#'    coordinate is \eqn{b+kR}, a fixed value \eqn{b}, or the allocation
#'    from `.split_values()`. Multiply once by \eqn{\sqrt{U_j}} per
#'    path fraction. Exchangeable units supply their projected values.
#' 2. For rotated correlations put \eqn{t=c\sqrt{(1-u)/u}} with
#'    share \eqn{u}. Standardizing the shifted intercept covariance
#'    gives \eqn{(r+t)/\sqrt{1-r^2+(r+t)^2}} for fitted correlation
#'    \eqn{r}. A partial coordinate \eqn{u} instead maps to
#'    \eqn{l+u(h-l)} on its conditional interval, as in `.cpc_target()`.
#' 3. Apply each realized exponential slope multiplier before reporting.
#'    A fixed intercept requires a fixed shift to stay an atom here.
#'    Save `raw` and `values` separately. Thus for any test region
#'    \eqn{A} the empirical probability is
#'    \deqn{\frac{\sum_{i:\,\mathrm{keep}_i}1\{w g(X_i)\in A\}}{\sum_i 1\{\mathrm{keep}_i\}}.}
#'
#' @section What must not change:
#' Use the same inclusion event as `.scalar_prior()`. Structural
#' membership comes from the state, independent of repeated draw values.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-scalar-tests.R` and `tests/testthat/test-hypothesis-allocations.R`.
#' @noRd
.scalar_projection <- function(a, target, conditional) {
  branches <- .scalar_case_set(target, conditional)
  n <- nrow(a$draws)
  y <- numeric(n)
  keep <- atom <- logical(n)
  index <- integer(n)
  for (j in seq_along(branches)) {
    s <- branches[[j]]
    rows <- which(s$rows)
    if (!length(rows)) next
    if (any(keep[rows])) .invalid("Overlapping scalar branch declarations.")
    keep[rows] <- TRUE
    index[rows] <- j
    atom[rows] <- s$fixed
    if (!is.null(s$projected)) {
      y[rows] <- s$projected$values[rows]
      next
    }
    value <- if (s$slope == 0) s$shift else if (!is.null(s$allocation)) {
      .split_values(s$allocation, a$draws[rows, , drop = FALSE])
    } else if (!is.null(s$values)) s$values[rows] else s$shift + s$slope * a$draws[rows, s$id]
    if (!is.null(s$split)) value <- value * sqrt(.split_values(s$split, a$draws[rows, , drop = FALSE]))
    if (!is.null(s$secondary)) value <- value * sqrt(.split_values(s$secondary, a$draws[rows, , drop = FALSE]))
    for (extra in s$additional) value <- value * sqrt(.split_values(extra, a$draws[rows, , drop = FALSE]))
    if (!is.null(s$rotation)) {
      rot <- s$rotation
      r <- rot$shift + rot$slope * a$draws[rows, rot$id]
      numerator <- r + rot$c * sqrt((1 - value) / value)
      value <- numerator / sqrt(1 - r^2 + numerator^2)
    }
    if (!is.null(s$correlation)) {
      lo <- s$correlation$lower[rows]
      value <- lo + value * (s$correlation$upper[rows] - lo)
    }
    if (!is.null(s$scale_shift)) {
      value <- value * s$scale_shift$multiplier[rows]
      atom[rows] <- atom[rows] & s$scale_shift$fixed[rows]
    }
    y[rows] <- value
  }
  if (!any(keep)) .density_stop("No retained draws define the requested scalar.", kind = "method")
  report <- if (isTRUE(target$logged)) log(y[keep]) else y[keep]^target$power
  values <- unname(target$weights[1L]) * report
  list(event = keep, atom = matrix(atom[keep]), values = matrix(values), raw = y[keep],
       index = index, branches = branches, contributors = .contributors(a, target, list(target$gate)))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Bounds of a continuous scalar projection
#'
#' @section Model and estimand of scalar bounds:
#' The raw continuous support envelope spans the smallest lower and
#' largest upper limits across eligible continuous branches. Isolated
#' fixed branches contribute no interval.
#'
#' @section Derivation:
#' 1. Sort affine images of the law endpoints. For a nonnegative root
#'    with limits \eqn{l,h} and oriented share limits \eqn{a_j,b_j},
#'    monotonicity gives \eqn{[l\prod_j\sqrt{a_j},h\prod_j\sqrt{b_j}]}.
#'    The split calculation uses only the first share and omits the
#'    offset of a moving root, so its interval can exclude valid draws.
#' 2. Use the natural envelopes \eqn{[-1,1]} for correlations,
#'    \eqn{[0,1]} for a unit total and \eqn{[0,\infty)} for a shifted
#'    SD. Take the range of the resulting intervals.
#'
#' @section What must not change:
#' Apply the reporting transformation after bounding the raw scale.
#' These envelopes need not describe every gap in the support.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-density.R`.
#' @noRd
.scalar_bounds <- function(projected) {
  bounds <- lapply(projected$branches, function(s) {
    s <- .normalize_scalar_branch(s)
    switch(s$kind,
      projected = s$projected$info$limits,
      correlation = ,
      rotation = c(-1, 1),
      scale_shift = c(0, Inf),
      fixed = NULL,
      multi_split = ,
      single_split = {
        limits <- c(s$split$law$lower, s$split$law$upper)
        if (s$split$reverse) limits <- 1 - rev(limits)
        if (s$slope == 0) s$shift * sqrt(limits) else s$slope * c(s$law$lower, s$law$upper) * sqrt(limits)
      },
      direct = sort(s$shift + s$slope * c(s$law$lower, s$law$upper))
    )
  })
  range(unlist(bounds))
}
