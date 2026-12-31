# Jeffreys priors of the effect and of the heterogeneity, given the other
# parameters. A normal model has the flat prior of its coefficients. The one of
# the heterogeneity SD follows from the marginal model y ~ N(X b, V + tau^2 S):
#   sqrt(tr[(M^-1 tau^2 S)^2] / rank(S)) / tau, M = V + tau^2 S.
# The declared law holds 1 / tau. The factor h, scaled to approach one for a
# large tau, is in the JAGS distribution and in .jeffreys_factor().

.improper_law <- function(law) {
  if (inherits(law, "bt_mixture")) return(any(vapply(law$laws, .improper_law, NA)))
  inherits(law, "bt_law") && isTRUE(law$distribution %in% c("flat", "reciprocal", "gammashape"))
}

.jeffreys_tau <- function(a) .improper_law(a$priors[["tau"]])

.improper_prior <- function(message) {
  stop(errorCondition(message, class = c("RoBMA_improper_prior", "RoBMA_input_error", "RoBMA_error"), call = NULL))
}

# The values with a positive prior probability
.atoms <- function(law) {
  if (inherits(law, "bt_mixture")) return(unlist(lapply(law$laws, .atoms)))
  if (inherits(law, "bt_law") && identical(law$distribution, "point")) law$lower
}

.law_limits <- function(law) {
  if (inherits(law, "bt_mixture")) unlist(lapply(law$laws, .law_limits)) else c(law$lower, law$upper)
}

# The order below which the absolute moments of a law are finite, on one side
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Tail orders for the propriety checks
#'
#' Identifies which prior tails can offset growth of the integrated likelihood.
#'
#' @section Model and estimand of the prior moment threshold:
#' For a proper scalar prior on \eqn{X}, use the threshold
#' \eqn{a=\sup\{p>0:E|X|^p<\infty\}}, or the corresponding threshold
#' of the positive or negative part for a specified `side`.
#'
#' @section Derivation:
#' 1. A finite mixture moment sums nonnegative component moments, so
#'    take the minimum index. An absent law gives infinity.
#' 2. For structured laws use infinity only for the light cases recognized
#'    by `.light_tails()` (fixed-scale ridge or ordered light parts).
#'    Otherwise use zero as a conservative flag.
#' 3. For ordinary laws a bounded requested side gives infinity before
#'    `BayesTools::bt_tail_index()` assigns zero to improper laws.
#'
#' @section What must not change:
#' The light-tail screen is stricter than finiteness of polynomial moments.
#' For example a log weight may need an exponential moment.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jeffreys.R`.
#' @noRd
.tail_index <- function(law, side = 0) {
  if (is.null(law)) return(Inf)
  if (inherits(law, "bt_mixture")) return(min(vapply(law$laws, .tail_index, 0, side = side)))
  if (inherits(law, "structured_law")) return(if (.light_tails(law)) Inf else 0)
  if ((side < 0 && law$lower > -Inf) || (side > 0 && law$upper < Inf)) return(Inf)
  BayesTools::bt_tail_index(law)
}

# Is a prior normal or bounded, in all of its components?
.light_tails <- function(law) {
  if (is.null(law)) return(TRUE)
  if (inherits(law, "bt_mixture")) return(all(vapply(law$laws, .light_tails, NA)))
  if (inherits(law, "structured_law")) {
    if (identical(law$distribution, "regularized")) return(law$family == "ridge" && is.numeric(law$scale))
    parts <- Filter(function(part) inherits(part, "bt_law"), unclass(law))
    return(identical(law$distribution, "ordered") && all(vapply(parts, .light_tails, NA)))
  }
  law$distribution %in% c("point", "normal") || (is.finite(law$lower) && is.finite(law$upper))
}

# Refuse improper priors that are not the Jeffreys prior of the parameter in
# this model or that certainly give an improper posterior. A warning reports
# unusual models for which simple conditions do not show a proper posterior.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Flat coefficients and powers of a normal likelihood
#'
#' Checks the use of improper laws before the model is fitted.
#'
#' @section Model and estimand of posterior propriety:
#' For normal estimates the one-parameter information of a location
#' coefficient is \eqn{x^\top M^{-1}x}, constant in that coefficient.
#' Use Lebesgue measure for each flat effect. With \eqn{p} such effects,
#' the target is finiteness of the likelihood integral over them and the
#' remaining priors, including `.jeffreys_factor()` for a Jeffreys SD.
#'
#' @section Derivation:
#' 1. An arbitrary flat density constant survives a model comparison
#'    unless the same parameter and units occur on both sides. Exclude
#'    null switches on improper coordinates and unsupported prior types.
#' 2. For independent rows with powered marginal normal densities,
#'    variance \eqn{v_i+t^2d_i^2} and fixed positive relative scales,
#'    each density contributes order \eqn{t^{-w_i}} at large SD \eqn{t}
#'    over effects of order \eqn{t}. Setting \eqn{\beta=t b}
#'    contributes the volume factor \eqn{t^p}.
#' 3. Thus the tail needs the moment of order \eqn{p-\sum_i w_i}
#'    below `tau_tail` from `.tail_index()`. If all deviations are
#'    conditioned on, powering the sampling density first gives
#'    a normal density with variance \eqn{v_i/w_i} multiplied by
#'    \eqn{(2\pi v_i)^{(1-w_i)/2}/\sqrt{w_i}}. Adding the random
#'    variance on integration applies to this Gaussian factor alone.
#'    For independent product rows, power the entire selected density
#'    \eqn{f(y_i\mid u)\omega_{k(y_i)}/Z_i(u)} before integrating
#'    retained effects \eqn{u}. Here \eqn{Z_i(u)} is the conditional
#'    mean publication weight. Dependent candidates need a joint
#'    normalizer. Exempt rows retain their base density.
#' 4. Check selection branches with `.selection_propriety()`. For a
#'    Jeffreys SD require one always-present scale, no likelihood powers,
#'    and the residual variation checked by `.check_informed()`.
#'
#' @section What must not change:
#' These are screens. Uncertain tails produce warnings. The location prior
#' omits any determinant depending on other parameters.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jeffreys.R`.
#' @noRd
.check_improper <- function(spec) {
  improper <- names(Filter(.improper_law, c(spec$priors, spec$nulls)))
  branches <- if (is.null(spec$bias)) list() else spec$bias$branches
  if (any(vapply(branches, function(b) .improper_law(b$law) || .improper_law(b$weights$prior), NA))) {
    .improper_prior("Publication bias parameters need proper priors.")
  }
  if (!length(improper)) return(invisible(NULL))
  kind <- function(id) spec$priors[[id]]$distribution
  effects <- intersect(improper, spec$design$ids)
  other <- setdiff(improper, c(effects, "tau"))
  if (length(other)) {
    .improper_prior(paste0("prior_jeffreys() is available for the effect, the moderators and the heterogeneity. Use a proper prior for '", other[1L], "'."))
  }
  if (any(improper %in% names(spec$nulls))) {
    .improper_prior("A parameter that can be excluded needs a proper prior, because its Bayes factor depends on the constant of an improper one. Remove its null prior or use a proper prior.")
  }
  if (spec$family != "normal") {
    .improper_prior("The Jeffreys priors of binomial and Poisson models are not available. Use proper priors.")
  }
  if (!all(vapply(effects, kind, "") == "flat")) .improper_prior("Use prior_jeffreys(\"location\") for the effect and the moderators.")
  if (any(vapply(effects, function(id) !is.null(attr(spec$priors[[id]], "multiply_by", exact = TRUE)), NA))) {
    .improper_prior("prior_jeffreys() does not support 'multiply_by'.")
  }
  uncertain <- character()
  scales <- c(spec$priors[names(spec$priors) %in% spec$group], spec$nulls[names(spec$nulls) %in% spec$group])
  tau_tail <- min(Inf, vapply(scales, .tail_index, 0))
  slopes <- c(spec$scale$ids[-1L], unlist(lapply(spec$component_scale$roots, `[[`, "ids"), use.names = FALSE))
  slope_laws <- c(spec$priors[names(spec$priors) %in% slopes], spec$nulls[names(spec$nulls) %in% slopes])
  light <- all(vapply(slope_laws, .light_tails, NA))
  selection <- vapply(seq_along(branches), .selection_propriety, "", spec = spec, effects = effects, tau_tail = tau_tail, light = light)
  if (any(selection == "improper")) {
    .improper_prior("The posterior is improper. The publication weights can explain the estimates for any size of the effect or the heterogeneity. Use wf_cumulative() or weights with a normal, bounded or beta prior.")
  }
  if (any(selection == "uncertain")) uncertain <- c(uncertain, "the prior of the publication weights has heavy tails or allows a weight of zero")
  # With all deviations retained, powers change the sampling variance
  # of the Gaussian factor. Selection is screened separately above.
  retained <- !is.null(spec$selection) && identical(spec$selection$roles[["estimate"]], "condition") && !length(spec$selection$integrated)
  if (length(effects) && !is.null(spec$weights) && !retained) {
    if (sum(spec$weights) <= length(effects) - tau_tail) {
      if (is.null(spec$V) && !isTRUE(spec$multilevel)) {
        .improper_prior("The posterior is improper. The likelihood weights are too small for the number of flat effects and the prior of the heterogeneity. Use proper priors of the effects.")
      }
      uncertain <- c(uncertain, "the likelihood weights are small for the number of flat effects")
    }
    if (!light) uncertain <- c(uncertain, "a slope of the scale has a heavy-tailed prior")
  }
  if (!"tau" %in% improper) return(.warn_improper(uncertain))
  if (kind("tau") != "reciprocal") .improper_prior("Use prior_jeffreys(\"scale\") for the heterogeneity.")
  if (!is.null(spec$weights)) .improper_prior("The Jeffreys prior of the heterogeneity is not defined with likelihood weights. Use a proper prior.")
  if (!is.null(spec$component_scale) || !is.null(spec$mv$shared_sd)) {
    .improper_prior("The Jeffreys prior is available for one total heterogeneity, not for separate SDs of random effects. Use proper priors.")
  }
  if (length(spec$mv$switches) || length(spec$mv$component_plan$gates)) {
    .improper_prior("The Jeffreys prior of the heterogeneity is not available if random effects can be excluded. Use a proper prior.")
  }
  uncertain <- c(uncertain, .check_informed(spec, slope_laws))
  .warn_improper(uncertain)
}

.warn_improper <- function(reasons) {
  if (length(reasons)) warning(warningCondition(
    paste0("The posterior can be improper with these priors, because ", paste(unique(reasons), collapse = " and "),
           ". Check that the estimates do not drift to extreme values, or use other priors."),
    class = c("RoBMA_improper_warning", "simpleWarning"), call = NULL))
  invisible(NULL)
}

# With the Jeffreys prior of tau, the posterior is proper if the likelihood
# decreases in tau after integrating the flat effects, for slopes of the scale
# without a special relation and for all values with a prior probability. The
# integral over tau grows linearly in a slope if the flat effects fit the
# estimates with the largest heterogeneity.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Scale regressions with flat effects
#'
#' Checks for heterogeneity in directions left after integrating flat coefficients.
#'
#' @section Model and estimand of residual information on the SD:
#' Let \eqn{Q} span the flat location columns with orthonormal columns.
#' For a Jeffreys SD \eqn{t} and fixed scale slopes, does the likelihood
#' integrated over flat effects decay in \eqn{t} in each prior state?
#'
#' @section Derivation:
#' 1. In orthogonal coordinates along and across `Q`, integrating
#'    the flat coefficients removes the first coordinates up to the
#'    constant \eqn{|X_f^\top X_f|^{-1/2}} for full-rank flat design
#'    \eqn{X_f}. Only covariance on the residual space supplies decay.
#' 2. For a random span `loadings`, `.informs_tau()` checks whether
#'    \eqn{(I-QQ^\top)\,\mathrm{loadings}} has an absolute entry at
#'    least \eqn{10^{-8}}. Each surviving variance direction grows
#'    as \eqn{t^2}, giving one inverse power in the normal density.
#'    No surviving direction leaves the divergent \eqn{dt/t} tail.
#' 3. `.scale_states()` uses representative continuous slopes and
#'    atoms. `.joint_states()` combines terms with common inclusion
#'    within a term and distinct mixture choices per column. Above
#'    the enumeration limit use two representative states and flag
#'    incomplete coverage. `.jeffreys_shares()` includes endpoint atoms
#'    and uses one interior share for the common interior span.
#' 4. For a heavy slope of magnitude \eqn{b}, sort by the signed predictor
#'    `z`. If the rows at the maximum are absorbed by the flat design,
#'    the next smaller predictor can leave a range of \eqn{\log t}
#'    of width proportional to \eqn{b} before residual decay begins.
#'    Hence the first-moment check on each side and the repeat of
#'    `.informs_tau()` with only `largest` rows of the loadings kept.
#'
#' @section What must not change:
#' A generic continuous slope is a rank probe. Because `.jeffreys_loadings()`
#' normalizes over all rows, a zero-loading row can suppress all informative
#' entries below the threshold and cause a false refusal.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jeffreys.R`.
#' @noRd
.check_informed <- function(spec, laws) {
  effects <- names(Filter(.improper_law, spec$priors[spec$design$ids]))
  if (!length(effects)) return(NULL)
  states <- .scale_states(spec)
  if (!all(vapply(states, .informs_tau, NA, spec = spec))) {
    .improper_prior("The posterior is improper, because the estimates do not inform the heterogeneity with flat priors of the effects. Use proper priors.")
  }
  structured <- any(vapply(laws, inherits, NA, "structured_law"))
  if (isTRUE(attr(states, "partial")) || (structured && !.informs_tau(spec, 0 * states[[1L]]))) {
    return("the estimates may not inform the heterogeneity for some slopes of the scale")
  }
  ids <- spec$scale$ids[-1L]
  tail <- function(id, side = 0) min(.tail_index(spec$priors[[id]], side), .tail_index(spec$nulls[[id]], side))
  heavy <- which(vapply(ids, tail, 0) <= 1)
  for (j in heavy) for (side in c(-1, 1)) {
    if (tail(ids[j], side) > 1) next
    z <- side * spec$scale$matrix[, j + 1L]
    for (state in states) for (share in .jeffreys_shares(spec)) {
      state[j] <- 0
      # the largest heterogeneity of the estimates with random effects
      random <- rowSums(abs(.jeffreys_loadings(spec, share))) > 0
      largest <- random & max(z[random]) - z < 1e-10 * max(1, abs(z[random]))
      if (!.informs_tau(spec, state, largest, share)) {
        if (structured) return("a slope of the scale has a heavy-tailed prior")
        .improper_prior("The posterior is improper. The flat effects fit the estimates with the largest heterogeneity and a slope of the scale has a heavy-tailed prior. Use a normal prior of the scale.")
      }
    }
  }
  if (length(heavy) > 1L) "several slopes of the scale have heavy-tailed priors"
}

# Is the posterior proper with the publication weights of a branch? A flat
# effect of order tau^2 makes one side of a one-sided rule improbable, with a
# probability of order exp(-tau^2). If the weight of the other side can be as
# small and all estimates are on the first side, the likelihood is constant. The
# same holds for effects of order tau and a large weight of an interval with
# all estimates, whose probability is of order 1 / tau. The posterior is
# improper if the prior of the weights does not decrease faster than the volume
# of these effects increases. This holds for the default selection model. The
# selected likelihood of an estimate given its true effect is integrable for any
# weights, unless the estimate is exactly at a cutoff, so models that condition on
# all random effects have the tails of a normal model. The likelihood of an
# estimate at a cutoff is unbounded in its true effect, which a flat effect or a
# random effect in the condition can move without a limit.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Propriety under publication selection
#'
#' Screens one branch for divergence caused by small or large publication weights.
#'
#' @section Model and estimand of the selection tail screen:
#' For a branch with interval weights \eqn{\omega_k}, the default
#' selected row density is \eqn{f(y)\omega_{k(y)}/\sum_k\omega_k P_f(k)}.
#' Check whether normalization can offset likelihood decay over the
#' \eqn{p} flat effects and the heterogeneity SD \eqn{t}. The SD prior
#' uses the model before selection.
#'
#' @section Derivation:
#' 1. Skip nonselection and cumulative branches. Also return `proper`
#'    for product weights with diagonal sampling errors integrated,
#'    all random effects retained and no one-sided cutoff hit.
#' 2. For one-sided selection, exempt rows and observations in the last
#'    bin constrain the flat effects. Subtract the rank of their design
#'    from `p` to get `free`. A mean of order \eqn{t^2} can make the
#'    observed tail probability exponentially small in \eqn{t^2}.
#'    A zero last weight or a negative log weight of order \eqn{t^2}
#'    can cancel that loss. Use `small` zero for a zero atom unless
#'    the last bin is occupied, which skips this test. For log weights
#'    use the left tail index and otherwise use infinity.
#'    For positive `free` compare growing volume with prior cost.
#' \deqn{2\,\mathrm{free}\ge 2\,\mathrm{small}+\mathrm{tau\_tail}.}
#' Refusal requires this inequality, the default product model with
#' integrated estimate effects, no correlated estimate kernel, no pinned
#' rows and a common shift in the flat design. Fixed weights stop here.
#' 3. For means of order \eqn{t}, a bounded interval has probability
#'    of order \eqn{1/t}. For a weight of order \eqn{t} the selected
#'    density inside can stay of constant order. For total likelihood
#'    power \eqn{W_k} in that bin, compare the cost of a large weight
#'    (index `large`) with the ordinary decay \eqn{t^{-W_k}}.
#'    Set `large` to the upper tail index of the weight. On the log
#'    scale a finite index gives zero, light or upper-bounded laws
#'    give infinity and other cases are unknown. Infinity ends the screen.
#' 4. Sum powers outside these bins into \eqn{W_0}. With zero as a
#'    lower bound for an unknown index, compute `volume` as
#' \deqn{p-W_0-\sum_k\min(W_k,\mathrm{large})-\mathrm{tau\_tail}.}
#' A negative exponent leaves the earlier decision unchanged. Otherwise
#' refuse only for the simple default model (no `V`, clustering or scale
#' regression) with a known index and either positive volume or positive
#' index. Other nonnegative cases are uncertain.
#'
#' @section What must not change:
#' Keep the observed bin, exemptions, direction and conditioning rule.
#' A row exactly at a cutoff can have unbounded conditional density.
#' The screen returns uncertainty for unresolved cases.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jeffreys.R`.
#' @noRd
.selection_propriety <- function(j, spec, effects, tau_tail, light) {
  plan <- spec$bias
  branch <- plan$branches[[j]]
  weights <- branch$weights
  if (branch$kind != "selection" || identical(weights$type, "cumulative")) return("proper")
  model <- branch$model
  product <- model$weight_rule == "product" && model$known_sampling_variance == "integrate"
  # the random effects of single estimates and the other ones
  single <- if (is.null(spec$V)) TRUE else vapply(spec$mv$terms, anyDuplicated, 0L) == 0L
  other <- if (is.null(spec$V)) isTRUE(spec$multilevel) else any(!single)
  integrated <- (any(single) && model$estimate_random_effects == "integrate") || (other && model$other_random_effects == "integrate")
  one_sided <- branch$side == "one-sided"
  cutoffs <- plan$z[is.finite(plan$z)][diff(plan$map[[j]]) != 0]
  distance <- abs(outer(plan$sign * spec$y / (if (is.null(spec$V)) spec$se else sqrt(diag(spec$V))), cutoffs, "-"))
  at_cutoff <- one_sided & !plan$exempt & rowSums(distance < 1e-10) > 0
  edge <- any(at_cutoff)
  if (product && !integrated && !edge && (is.null(spec$V) || !any(spec$V[row(spec$V) != col(spec$V)] != 0))) return("proper")
  default <- product && any(single) && model$estimate_random_effects == "integrate" && any(.jeffreys_shares(spec) < 1) &&
    is.null(spec$component_scale)
  correlated <- FALSE
  if (default && !is.null(spec$V)) {
    owner <- spec$mv$owner
    if (is.null(owner)) owner <- if (is.null(spec$mv$structure)) seq_along(spec$mv$kernel) else rep(1L, length(spec$mv$kernel))
    kernel <- Reduce(`+`, lapply(spec$mv$kernel[owner %in% which(single)], abs))
    default <- all(diag(kernel) > 0)
    correlated <- any(kernel[row(kernel) != col(kernel)] > 0)
  }
  size <- length(branch$steps) + 1L
  open <- !plan$exempt
  bin <- ifelse(open, plan$map[[j]][plan$region], 0L)
  p <- length(effects)
  X <- spec$design$matrix[, effects, drop = FALSE]
  fixed <- identical(weights$type, "fixed")
  logged <- identical(weights$scale, "log_omega")
  prior <- weights$prior
  simple <- default && is.null(spec$V) && !isTRUE(spec$multilevel) && is.null(spec$scale)

  # a small weight of the last interval of a one-sided rule
  zero <- if (fixed) weights$omega[size] == 0 else !logged && any(.atoms(prior) == 0)
  small <- if (zero) 0 else if (logged) .tail_index(prior, -1) else Inf
  state <- "proper"
  if (edge && is.finite(small)) {
    conditioned <- !default || (other && model$other_random_effects == "condition") || any(.jeffreys_shares(spec) == 1)
    moved <- p - if (all(at_cutoff)) 0L else qr(X[!at_cutoff, , drop = FALSE])$rank
    if (moved > 0L || (conditioned && is.finite(tau_tail))) state <- "uncertain"
  }
  if (one_sided && p && is.finite(small) && !(zero && any(bin == size))) {
    pinned <- !open | bin == size
    free <- p - if (any(pinned)) qr(X[pinned, , drop = FALSE])$rank else 0L
    if (free > 0L && 2 * free >= 2 * small + tau_tail) {
      shifts <- qr(cbind(X, 1))$rank == p
      # correlated estimates can make a flat effect less improbable
      if (default && !correlated && !any(pinned) && shifts) return("improper")
      state <- "uncertain"
    } else if (free > 0L && !light) state <- "uncertain"
  }
  if (fixed) return(state)

  # a large weight. A heavy-tailed logarithm of the weight has no moments and
  # one with exponential tails has an unknown number of them.
  large <- .tail_index(prior, 1)
  normal <- .light_tails(prior) || isTRUE(prior$upper < Inf)
  if (logged) large <- if (is.finite(large)) 0 else if (normal) Inf else NA
  if (identical(large, Inf)) return(state)
  if (!simple || (logged && p)) state <- "uncertain"
  inside <- open & bin > 1L & !(one_sided & bin == size)
  mass <- if (is.null(spec$weights)) rep(1, length(bin)) else spec$weights
  bins <- if (any(inside)) rowsum(mass[inside], bin[inside])[, 1L] else 0
  volume <- p - sum(mass[!inside]) - sum(pmin(bins, if (is.na(large)) 0 else large)) - tau_tail
  if (volume < 0) return(state)
  if (simple && !is.na(large) && (volume > 0 || large > 0)) "improper" else "uncertain"
}

# The slopes of the scale with different spaces of the random effects: values
# without a special relation, and the ones with a prior probability. The former
# change the scale of the estimates in 'rows' by a similar factor in any units,
# and there are several sets of them.
.scale_states <- function(spec, limit = 1024, rows = NULL, set = 1L) {
  ids <- spec$scale$ids[-1L]
  if (!length(ids)) return(list(numeric()))
  laws <- lapply(ids, function(id) Filter(Negate(is.null), list(on = spec$priors[[id]], off = spec$nulls[[id]])))
  # the sines of integers have no linear relation with rational coefficients
  generic <- sin(seq_along(ids)) / pmax(1, apply(abs(spec$scale$matrix[, -1L, drop = FALSE]), 2L, max))
  if (!is.null(rows)) {
    range <- apply(spec$scale$matrix[rows, -1L, drop = FALSE], 2L, function(z) diff(range(z)))
    generic <- (.75 + .25 * sin(seq_along(ids) + (set - 1) * length(ids))) / ifelse(range > 0, range, 1)
  }
  values <- function(law, j) c(if (.continuous_law(law)) generic[j], .atoms(law))
  states <- .joint_states(unname(spec$scale$terms[-1L]), laws, values, limit)
  partial <- is.null(states)
  if (partial) {
    # the predictors with a null prior are all included or all excluded
    first <- function(own) vapply(seq_along(ids), function(j) values(own(laws[[j]]), j)[1L], 0)
    states <- rbind(first(function(law) law[[1L]]), first(function(law) law[[length(law)]]))
  }
  structure(lapply(seq_len(nrow(states)), function(i) states[i, ]), partial = partial)
}

.continuous_law <- function(law) {
  parts <- if (inherits(law, "bt_mixture")) law$laws else list(law)
  !all(vapply(parts, function(part) identical(part$distribution, "point"), NA))
}

# All combinations of the values of coefficients, or NULL if there are too many.
# The coefficients of a term are included together, and each has its own
# component of a mixture. 'laws' has the prior 'on' and the null prior 'off' of
# every coefficient.
.joint_states <- function(terms, laws, values, limit) {
  parts <- lapply(unique(terms), function(term) {
    own <- which(terms == term)
    states <- lapply(names(laws[[own[1L]]]), function(state) {
      columns <- lapply(own, function(j) unique(values(laws[[j]][[state]], j)))
      if (prod(lengths(columns)) <= limit) unname(as.matrix(expand.grid(columns)))
    })
    if (!any(vapply(states, is.null, NA))) unique(do.call(rbind, states))
  })
  if (any(vapply(parts, is.null, NA)) || prod(vapply(parts, nrow, 0L)) > limit) return(NULL)
  index <- expand.grid(lapply(parts, function(part) seq_len(nrow(part))))
  states <- matrix(NA_real_, nrow(index), length(terms))
  for (k in seq_along(parts)) states[, terms == unique(terms)[k]] <- parts[[k]][index[[k]], ]
  states
}

# Does the likelihood decrease in tau after integrating the flat effects, with
# these slopes of the scale and all shares that have a prior probability? The
# estimates in 'rows' have heterogeneity.
.informs_tau <- function(spec, slopes, rows = TRUE, shares = .jeffreys_shares(spec)) {
  effects <- names(Filter(.improper_law, spec$priors[spec$design$ids]))
  Q <- if (length(effects)) qr.Q(qr(spec$design$matrix[, effects, drop = FALSE])) else matrix(0, length(spec$y), 0L)
  all(vapply(shares, function(share) {
    loadings <- rows * .jeffreys_loadings(spec, share, slopes)
    max(abs(loadings - Q %*% crossprod(Q, loadings))) >= 1e-8
  }, NA))
}

# The shares of the clusters with different spaces of the random effects: one
# inside the range, and 0 and 1 if they have a prior probability
.jeffreys_shares <- function(spec) {
  laws <- Filter(Negate(is.null), list(spec$priors[["rho"]], spec$nulls[["rho"]]))
  if (!length(laws)) return(.5)
  ends <- lapply(laws, function(law) intersect(.atoms(law), c(0, 1)))
  inside <- vapply(laws, function(law) .continuous_law(law) || !all(.atoms(law) %in% c(0, 1)), NA)
  unique(c(if (any(inside)) .5, unlist(ends)))
}

# Columns that span the random effects at this share and these slopes
.jeffreys_loadings <- function(spec, share, slopes = numeric()) {
  n <- length(spec$y)
  loadings <- if (!is.null(spec$V)) {
    kernel <- spec$mv$kernel
    if (length(kernel) == 2L && !is.null(spec$priors[["rho"]])) kernel <- kernel[c(share < 1, share > 0)]
    kernel <- Filter(function(K) any(K != 0), kernel)
    do.call(cbind, lapply(kernel, function(K) K / max(abs(K))))
  } else if (share == 1) outer(spec$cluster, unique(spec$cluster), "==") * 1 else diag(n)
  if (!length(slopes)) return(loadings)
  size <- drop(spec$scale$matrix[, -1L, drop = FALSE] %*% slopes)
  exp(size - max(size)) * loadings
}

# The rank of the covariance of the random effects of correlated estimates at
# a share of 0, inside the range, and at 1
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Rank for the Jeffreys constant
#'
#' Determines how many directions contribute information at large SD.
#'
#' @section Model and estimand of the random covariance rank:
#' For each supported state use \eqn{r=\mathrm{rank}(T)} at positive
#' SD, with separate ranks at zero, interior and unit shares of two
#' intercepts. The constant in `jeffreys::log_density()` requires
#' \eqn{r>0}. If every kernel vanishes, the empty loading list causes
#' a generic error before the prior can be evaluated.
#'
#' @section Derivation:
#' 1. For positive weights on positive semidefinite covariances the
#'    null space of the sum is the intersection of their null spaces,
#'    by nonnegativity of each quadratic form. Thus concatenate the
#'    active column spaces. With nonsingular coefficient correlation
#'    the design span likewise suffices.
#' 2. `.jeffreys_loadings()` drops excluded kernels, rescales nonzero
#'    kernels by their largest absolute entries and concatenates them.
#'    For ordinary clusters the span is full except at pure between
#'    variation, when group indicators suffice.
#' 3. Positive diagonal row scales preserve rank, so omit them here.
#'    In `.informs_tau()` their orientation matters, so multiply by
#'    \eqn{\exp(z_i^\top b-\max_j z_j^\top b)} instead.
#'    Sum QR ranks (tolerance \eqn{10^{-9}}) across `partition`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jeffreys.R` and `tests/testthat/test-maths-declared-priors.R`.
#' @noRd
.jeffreys_rank <- function(spec) {
  own <- !is.null(spec$priors[["rho"]]) && length(spec$mv$kernel) == 2L
  spec$scale <- NULL
  vapply(c(0, .5, 1), function(share) {
    loadings <- .jeffreys_loadings(spec, if (own) share else .5)
    sum(vapply(spec$mv$partition, function(rows) {
      block <- loadings[rows, , drop = FALSE]
      block <- block[, colSums(abs(block)) > 0, drop = FALSE]
      if (ncol(block)) qr(block, tol = 1e-9)$rank else 0
    }, 0))
  }, 0)
}

# The JAGS distribution of tau with the data and statements it needs. The
# relative SDs 'relative' of a scale regression come from bt_regression().
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Jeffreys SD in the fitted graph
#'
#' Builds the distribution call and its covariance inputs for JAGS.
#'
#' @section Model and estimand of the graph prior:
#' For \eqn{y\sim N(X\beta,V+t^2 S)} use the conditional density
#' \eqn{h/t} of `jeffreys::log_density()`. Hold all parameters of `S`
#' fixed in the information calculation and update `S` with the draw.
#'
#' @section Derivation:
#' 1. Let \eqn{d_i} be `relative` from `BayesTools::bt_regression()`
#'    or one. Pass \eqn{v_i}, \eqn{d_i^2}, share and group codes to
#'    `drmjeffreys()` for `jeffreys::clustered()`.
#' 2. With known `V` stack its blocks and corresponding kernel blocks
#'    in column order. Pass sizes, reordered \eqn{d_i}, kernel weights
#'    from `expr` and the state rank from `.jeffreys_rank()` to
#'    `drmjeffreyscov()`. Each block uses `jeffreys::dense()` with
#' \deqn{S_{ij}=d_i d_j\sum_k w_k K_{k,ij}.}
#' 3. `.compile()` passes the distribution as `improper` to
#'    `BayesTools::bt_regression()` in place of the reciprocal law.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jeffreys.R`.
#' @noRd
.jeffreys_code <- function(spec) {
  if (!.jeffreys_tau(spec)) return(NULL)
  n <- length(spec$y)
  scaled <- !is.null(spec$scale)
  if (is.null(spec$V)) {
    clusters <- isTRUE(spec$multilevel)
    data <- list(jeffreysVariance = spec$se^2, jeffreysGroup = if (clusters) as.integer(spec$cluster) else rep(1, n))
    if (!scaled) data$jeffreysAmount <- rep(1, n)
    return(list(data = data, code = if (scaled) "for(i in 1:N){ jeffreysAmount[i] <- relative[i]^2 }",
                prior = sprintf("drmjeffreys(jeffreysVariance[], jeffreysAmount[], %s, jeffreysGroup[])", if (clusters) "rho" else "0")))
  }
  blocks <- spec$mv$partition
  rank <- spec$mv$jeffreys_rank
  stack <- function(M, rows) as.numeric(M[rows, rows, drop = FALSE])
  data <- list(
    jeffreysV = unlist(lapply(blocks, stack, M = spec$V)),
    jeffreysK = unlist(lapply(blocks, function(rows) lapply(spec$mv$kernel, stack, rows = rows))),
    jeffreysSize = lengths(blocks))
  code <- c(if (all(rank == rank[2L])) sprintf("jeffreysRank <- %d", rank[2L]) else {
    sprintf("jeffreysRank <- %d + (%d) * equals(rho, 0) + (%d) * equals(rho, 1)", rank[2L], rank[1L] - rank[2L], rank[3L] - rank[2L])
  }, sprintf("jeffreysWeight[%d] <- %s", seq_along(spec$mv$expr), spec$mv$expr))
  if (scaled) {
    data$jeffreysRow <- unlist(blocks)
    code <- c(code, "for(i in 1:N){ jeffreysRelative[i] <- relative[jeffreysRow[i]] }")
  } else data$jeffreysRelative <- rep(1, n)
  list(data = data, code = code, prior =
    "drmjeffreyscov(jeffreysV[], jeffreysK[], jeffreysWeight[], jeffreysRelative[], jeffreysSize[], jeffreysRank)")
}

# log(h) for every draw. The prior density of tau is h / tau.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Jeffreys correction in posterior calculations
#'
#' Supplies the factor needed by the bridge and by conditional density calculations.
#'
#' @section Model and estimand of the prior correction:
#' For the pre-selection normal model with covariance \eqn{M=V+T},
#' the stored reciprocal law accounts for \eqn{1/t} at the intercept
#' SD \eqn{t}. The remaining log prior per draw is
#' \deqn{\log h=\tfrac12\log\{\mathrm{tr}[(M^{-1}T)^2]/\mathrm{rank}(T)\}.}
#'
#' @section Derivation:
#' 1. `tau` already contains \eqn{t d_i} from `.study_scales()`.
#'    Pass squared sampling errors, group and share or the known
#'    covariance, kernels, `.mv_weights()`, partition and state rank.
#'    The native routines evaluate `jeffreys::log_density()` at one,
#'    since the SD is already included in `T`.
#' 2. For a conditional proposal `.jeffreys_change()` subtracts the
#'    retained \eqn{\log h} from the proposed one, matching repeated
#'    `rows` back to each original draw.
#'
#' @section What must not change:
#' Recompute the correction when a share, slope or correlation changes
#' even at fixed intercept SD. Count the reciprocal density only once.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-declared-priors.R` and `tests/testthat/test-jeffreys.R`.
#' @noRd
.jeffreys_factor <- function(a, draws, tau = .study_scales(a, draws)) {
  storage.mode(tau) <- "double"
  if (is.null(a$V)) {
    share <- if (isTRUE(a$multilevel)) as.numeric(.between_share(a, draws)) else numeric(nrow(draws))
    group <- if (isTRUE(a$multilevel)) as.numeric(a$cluster) else rep(1, length(a$y))
    return(.Call(C_rm_jeffreys, tau, as.numeric(a$se^2), share, group))
  }
  rank <- a$mv$jeffreys_rank
  rank <- if (all(rank == rank[2L])) rep(rank[2L], nrow(draws)) else rank[2L - (draws[, "rho"] == 0) + (draws[, "rho"] == 1)]
  weights <- .mv_weights(a, draws)
  storage.mode(weights) <- "double"
  .Call(C_rm_jeffreys_cov, a$V, a$mv$kernel, weights, tau, lapply(a$mv$partition, as.integer), as.numeric(rank))
}

# The change of log(h) from the retained draws 'rows' to a proposal
.jeffreys_change <- function(a, rows, draws, tau) {
  own <- unique(rows)
  .jeffreys_factor(a, draws, tau) - .jeffreys_factor(a, a$draws[own, , drop = FALSE])[match(rows, own)]
}

# The density of tau^2 at zero is the limit of h / tau times 1 / (2 tau), whose
# factors are zero and infinite there. Use a value next to zero instead.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Right limit of a scale density
#'
#' @section Model and estimand of the ordinate at zero:
#' For \eqn{u=t^q}, \eqn{q=1,2}, evaluate the right limit of the
#' posterior density on the requested scale. The Jacobian is
#' \eqn{dt/du=1/(q t^{q-1})}. With nonsingular `V`, \eqn{h=O(t^2)}
#' so the prior contribution \eqn{h/(q t^q)} can be finite and
#' nonzero on the variance scale.
#'
#' @section Derivation:
#' Replace zero by \eqn{(10^{-4}\min\{\min_{s:t_s>0}t_s,\min_i\sqrt{V_{ii}}\})^q}
#' using the smallest positive draw and sampling SD as reference
#' scales, leaving the Jacobian to the caller.
#'
#' @section What must not change:
#' This is a numerical approximation to a limit. It adds no atom at zero.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jeffreys.R`.
#' @noRd
.positive_scale <- function(a, value, power = 1) {
  zero <- value == 0
  if (any(zero)) {
    tau <- a$draws[, "tau"]
    value[zero] <- (1e-4 * min(tau[tau > 0], sqrt(if (is.null(a$V)) a$se^2 else diag(a$V))))^power
  }
  value
}

# A null hypothesis at a limit of an allocation or a correlation can lower the
# rank of the random effects. The prior of the heterogeneity then has another
# constant, and the posterior can be improper. The rank is known at the limits
# of the share of two random intercepts. Other limits are refused, except for a zero
# correlation. 'value' is on the scale of the projection 'z'.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Propriety under a point restriction
#'
#' Checks whether fixing a parameter can remove information on heterogeneity.
#'
#' @section Model and estimand of the restricted prior check:
#' For a linear null \eqn{w^\top b=c} or an allocation or correlation
#' fixed to a point, check that the posterior under the restriction
#' can use the same improper prior convention as the fitted model.
#'
#' @section Derivation:
#' 1. For singular `V`, call `.improper_redundancy()` for bias targets
#'    or those without `cases`. Only branches containing all restricted
#'    IDs contribute. Stop here unless the SD has a Jeffreys prior.
#' 2. For a restriction on scale slopes, zero entries of \eqn{w} whose
#'    main prior is a point to obtain \eqn{f}. For \eqn{f^\top f>0},
#'    project each slope state onto the plane.
#' \deqn{b_0=b+f(c-w^\top b)/(f^\top f).}
#' Since \eqn{w^\top f=f^\top f}, the restriction holds. Repeat
#' `.informs_tau()` at these slopes.
#' 3. For `rho` undo any affine share transformation by subtracting
#'    `shift` and dividing by `slope`. Compare endpoint and interior
#'    ranks. For other random targets check prior or projected bounds,
#'    allowing zero for fields `rho`, `rho_total` and `correlation`.
#'
#' @section What must not change:
#' Refuse rank-changing endpoints and unsupported boundary tests.
#' No posterior sample determines rank.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jeffreys.R` and `tests/testthat/test-redundant-estimates.R`.
#' @noRd
.check_point_null <- function(a, target, z, value) {
  bias <- identical(target$component, "bias")
  if (isTRUE(a$mv$singular) && (bias || is.null(target$cases))) {
    weights <- if (bias) setNames(1, names(target$weights)[1L]) else target$weights[target$weights != 0]
    if (.improper_redundancy(a, list(weights = weights, value = value))) {
      .improper_prior(paste("The Bayes factor is not defined. The posterior of the null hypothesis is improper, because the sampling covariance is singular",
                            "and the estimates satisfy the null hypothesis without heterogeneity."))
    }
  }
  if (!.jeffreys_tau(a)) return(invisible(NULL))
  weights <- target$weights[target$weights != 0]
  if (identical(target$component, "scale") && all(names(weights) %in% a$scale$ids[-1L])) {
    # Move the free slopes to the null hypothesis
    ids <- a$scale$ids[-1L]
    weights <- weights[match(ids, names(weights))]
    weights[is.na(weights)] <- 0
    free <- weights * !vapply(ids, function(id) identical(a$priors[[id]]$distribution, "point"), NA)
    null <- lapply(.scale_states(a), function(state) state + free * (value - sum(weights * state)) / sum(free^2))
    if (!all(vapply(null, .informs_tau, NA, spec = a))) {
      .improper_prior("The posterior of the null hypothesis can be improper, because the estimates do not inform the heterogeneity with flat priors of the effects.")
    }
  }
  if (!identical(target$component, "random")) return(invisible(NULL))
  case <- target$cases[[1L]]
  if (is.null(case)) value <- value / target$weights[[1L]]
  id <- if (is.null(case)) names(target$weights) else case$id
  if (identical(id, "rho")) {
    share <- if (is.null(case)) value else (value - case$shift[1L]) / case$slope[1L]
    end <- which(abs(share - c(0, 1)) < 1e-10)
    rank <- if (is.null(a$V)) c(length(a$y), length(a$y), length(unique(a$cluster))) else a$mv$jeffreys_rank
    if (!length(end) || rank[c(1L, 3L)][end] == rank[2L]) return(invisible(NULL))
  } else {
    laws <- c(a$priors[id], a$nulls[id])
    bounds <- if (is.null(case)) unlist(lapply(Filter(Negate(is.null), laws), .law_limits)) else .scalar_bounds(z)
    if (all(abs(value - bounds) > 1e-10)) return(invisible(NULL))
    field <- .parse_parameter_ref(target$term, .random_owners(a))$key
    if (value == 0 && field %in% c("rho", "rho_total", "correlation")) return(invisible(NULL))
  }
  .improper_prior("With a Jeffreys prior of the heterogeneity, this limit of an allocation or a correlation cannot be tested. Fit the model without this part of the random effects and compare the models with bf().")
}
