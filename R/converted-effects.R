# Standard deviations and correlations of random effects that several fitted parameters
# determine, such as the SD of the intercept at x = 0 after ~ 1 + x | study.

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior and posterior of converted random-effect quantities
#'
#' `.projected_prior()` and `.converted_parts()` give the prior of an SD or correlation without a
#' coordinate of its own to `.prior_request()`. `.projected_target()` and `.converted_cases()`
#' associate it with the posterior draws of the same quantity from `.random_measures()`.
#'
#' @section Model and estimand of projected correlation probabilities:
#' For the fitted covariance \eqn{T^2G} of the coefficients and the weights \eqn{x,y} of reported ones,
#' the targets are \eqn{T\sqrt{xGx^\top}}, the correlation of \eqn{xu} and \eqn{yu}, and the multiple correlation
#' of \eqn{xu} with the deviations of a factor. Their laws are those under the priors of the SDs, shares
#' and correlations in the model.
#'
#' @section Derivation:
#' 1. `BayesTools::bt_random_law()` gives a closed form where the law does not depend on the SDs:
#'    `law` of a variable \eqn{U} with the
#'    quantity equal to \eqn{a+bU}, or \eqn{\sqrt U} if `root` is true.
#'    `.projected_probability()` passes `law`, threshold, `slope` and `shift` to
#'    `BayesTools::bt_law_probability()` for affine density, tails and atom.
#'    For a square root it passes \eqn{t^2} and multiplies the density by \eqn{2t}.
#'    With \eqn{U\sim\mathrm{Beta}(k/2,b)} the density of \eqn{\sqrt U} at zero has the
#'    right limit \eqn{2/B(1/2,b)} for \eqn{k=1} and zero otherwise.
#' 2. Otherwise `BayesTools::bt_derived_law()` integrates the quantity over the independent coordinates of
#'    `BayesTools::bt_covariance_at()`, the shares of enclosing allocations in `fractions` and the law `base` of the
#'    common SD. With independent SDs \eqn{S_j}, \eqn{T} is their root mean square. If the moderators
#'    divide the total variance with \eqn{T}, neither \eqn{T} nor the shares are independent of it. `.divided_unit_part()`
#'    then computes the quantity divided by \eqn{T} and the part of the total at the same draws of all shares.
#' 3. The values at which a state of these laws has one value are points. The rest has the density \eqn{f/(1-p)}, for the
#'    probability \eqn{p} of all points.
#'
#' @section What must not change:
#' Preserve atoms and exclude undefined correlations. The prior and the draws have the same units. The
#' density of an SD that mixes several SDs has no useful value at zero, so that a test against zero is refused.
#'
#' @section Decisions:
#' * `2026-10-30-centered-factors-are-exchangeable-units`
#' * `2027-01-01-two-modes-of-factor-summaries`
#' * `2027-01-01-formula-parsing-changes-treatment-factors-only`
#'
#' @section Checks:
#' * `tests/testthat/test-coefficient-coding.R`
#' * `tests/testthat/test-converted-effects.R`
#' * `tests/testthat/test-maths-likelihood.R`
#' * `maths/checks/shared-factor.wl`
#' * `maths/checks/projected-correlation.wl`
#'
#' @param plan Covariance specification.
#' @param label Name of the correlation.
#' @param quantity Record of `.plan_quantities()`.
#' @param base Law of the common SD of the block, unless its SDs are independent.
#' @param multiplier Factor of an SD.
#' @param fractions Laws of the variance fractions of enclosing allocations.
#' @param standardized Whether to use fitted coordinates.
#' @return Weighted prior components, or the scalar target with its cases.
#' @noRd
.converted_parts <- function(plan, quantity, base = NULL, multiplier = 1, fractions = list()) {
  sd <- quantity$type == "sd"
  own <- names(plan$laws)
  laws <- plan$laws
  names(fractions) <- sprintf("fraction%d", seq_along(fractions))
  laws[names(fractions)] <- fractions
  if (!is.null(base)) laws$common_sd <- base
  value <- function(x) {
    weights <- BayesTools::bt_covariance_at(plan, x[, own, drop = FALSE])$weights
    result <- BayesTools::bt_random_values(quantity, function(left, right) .covariance_product(weights, plan$pairs, left, right))
    if (!sd) return(result)
    common <- if (is.null(base)) sqrt(rowMeans(x[, plan$axis_ids, drop = FALSE]^2)) else x[, "common_sd"]
    for (fraction in names(fractions)) common <- common * sqrt(x[, fraction])
    multiplier * common * result
  }
  if (!length(laws)) {
    # One coefficient behind a correlation leaves no free parameter
    return(list(.prior_component(prior("point", list(round(value(matrix(0, 1L, 0L)), 9))))))
  }
  stopped <- function(e) .density_stop(paste0("The prior of this quantity is unavailable. ", conditionMessage(e)), kind = "method")
  integrate <- function(draws) BayesTools::bt_with_seed(1L, BayesTools::bt_derived_law(value, laws, draws = draws))
  curve <- tryCatch(integrate(8192L), BayesTools_prior_improper = stopped, BayesTools_linear_target_unavailable = stopped)
  nodes <- attr(curve, "nodes")
  constant <- if (sd) nodes$value[nodes$atom] else round(nodes$value[nodes$atom], 9)
  points <- tapply(nodes$mass[nodes$atom], constant, sum)
  parts <- Map(function(at, mass) .prior_component(prior("point", list(at)), mass), as.numeric(names(points)), as.numeric(points))
  rest <- nodes[!nodes$atom, , drop = FALSE]
  if (!nrow(rest)) return(structure(parts, constant = attr(curve, "constant")))
  limits <- quantity$support
  drawn <- new.env(parent = emptyenv())
  drawn$integrate <- integrate
  law <- list(distribution = "derived", curve = curve, drawn = drawn, points = as.numeric(names(points)), point_mass = as.numeric(points), nodes = rest$value,
              # the density of the square at zero, where the SD has the order of a common SD
              zero_square = if (sd && !is.null(base)) .law_variance_zero_density(base),
              lower = limits[1L], upper = limits[2L], sd = sd, behind = if (sd) .fitted_sds(plan, quantity, !is.null(base)), label = "derived from the priors of the random effects")
  structure(c(parts, list(.prior_component(law, sum(rest$mass)))), constant = attr(curve, "constant"))
}

# The draws of the coordinates of a covariance plan
# Model and estimand in `.converted_parts()`.
.plan_draws <- function(a, block, plan, draws = a$draws) {
  ids <- if (length(a$mv$components)) a$mv$component_plan$ids[[block]] else setNames(nm = names(plan$laws))
  ids <- ids[ids %in% colnames(draws)]
  matrix(draws[, unname(ids)], nrow(draws), length(ids), dimnames = list(NULL, names(ids)))
}

# The fitted SDs that an SD in original units combines, and whether they divide a common one
# Model and estimand in `.converted_parts()`.
.fitted_sds <- function(plan, quantity, shared) {
  used <- colSums(quantity$left != 0) > 0 & !.zero_effects(plan)
  index <- if (is.null(plan$sd_index)) seq_along(used) else plan$sd_index
  list(names = paste0("tau(", .sd_labels(plan)[unique(index[used])], ")"), shared = shared)
}

# The continuous part of a derived law: its density and the probabilities of both sides
# Model and estimand in `.converted_parts()`.
.derived_values <- function(law, at, curve = law$curve) {
  mass <- 1 - sum(law$point_mass)
  inside <- at > law$lower & at < law$upper
  result <- list(density = numeric(length(at)), below = as.numeric(at >= law$upper), above = as.numeric(at <= law$lower), atom = numeric(length(at)))
  if (!any(inside)) return(result)
  p <- curve(at[inside])
  beside <- function(compare) drop(outer(at[inside], law$points, compare) %*% law$point_mass)
  result$density[inside] <- p$density / mass
  result$below[inside] <- pmin(1, pmax(0, (p$below - beside(`>`)) / mass))
  result$above[inside] <- 1 - result$below[inside]
  result
}

# The same for both choices of units
# Model and estimand in `.converted_parts()`.
.all_projected <- function(plan) unique(c(.projected_labels(plan, TRUE), .projected_labels(plan, FALSE)))

# Whether a correlation has a target of `.projected_target()`, also if it is not defined in these units
# Model and estimand in `.converted_parts()`.
.is_projected <- function(plan, label, standardized) {
  label %in% .projected_labels(plan, standardized) ||
    label %in% .all_projected(plan) && !label %in% c(names(.cpc_labels(plan)), plan$cor_label)
}

# The density for a plot
# Model and estimand in `.converted_parts()`.
.derived_curve <- function(law, x) {
  drawn <- law$drawn
  .knot_curve(law, x, function(at) {
    if (is.null(drawn$curve)) drawn$curve <- drawn$integrate(4096L)
    .derived_values(law, at, drawn$curve)$density
  })
}

# A smooth curve through at most 64 values of a density that takes long to compute. Every
# panel asks for it again, so that `drawn` of the law keeps the last ones. With 'peak' zero can have a narrow peak.
# Model and estimand in `.converted_parts()`.
.knot_curve <- function(law, x, density, peak = FALSE) {
  drawn <- law$drawn
  for (old in drawn$values) if (identical(old$x, x)) return(old$y)
  at <- sort(unique(x[x > law$lower & x < law$upper]))
  y <- numeric(length(x))
  if (length(at) > 64L) {
    peak <- peak && at[1L] < 0 && at[length(at)] > 0
    knots <- at[unique(round(seq(1, length(at), length.out = if (peak) 48L else 64L)))]
    if (peak) {
      near <- (at[length(at)] - at[1L]) * 10^seq(-4, -1.5, length.out = 8L)
      near <- c(-near, if (!isTRUE(law$singular)) 0, near)
      knots <- sort(unique(c(knots[knots != 0], near[near > at[1L] & near < at[length(at)]])))
    }
    own <- x > law$lower & x < law$upper
    y[own] <- pmax(0, stats::splinefun(knots, density(knots), method = "monoH.FC")(x[own]))
  } else if (length(at)) y <- density(x)
  drawn$values <- utils::tail(c(drawn$values, list(list(x = x, y = y))), 4L)
  y
}

# The prior components of a correlation
# Model and estimand in `.converted_parts()`.
.projected_prior <- function(plan, label, standardized) {
  quantity <- .any_quantities(plan, standardized)[[label]]
  if (is.null(quantity)) .invalid(paste0("The random effects have no correlation '", label, "'", if (standardized) " in standardized units", "."))
  law <- BayesTools::bt_random_law(quantity, plan, .zero_effects(plan))
  if (is.null(law)) return(.converted_parts(plan, quantity))
  limits <- if (quantity$type == "total") c(0, 1) else c(-1, 1)
  if (law$law$distribution == "point") {
    at <- law$shift + law$slope * law$law$lower
    return(list(.prior_component(prior("point", list(if (law$root) sqrt(at) else at)))))
  }
  mapped <- if (law$root) .mapped_prior(law$law, "sqrt") else
    if (law$slope == 1 && law$shift == 0) law$law else .mapped_prior(law$law, "affine", law$slope, law$shift)
  list(c(.prior_component(mapped), list(closed = c(law, list(limits = limits)))))
}

# The cases of a scalar target for the prior components of a derived quantity. Draws are at a point of
# this prior if their coordinates are in a component that makes the quantity constant. Others can be very close
# to it, such as correlations of -1 with a distant origin of the predictor.
# Model and estimand in `.converted_parts()`.
.projected_cases <- function(parts, values, draws, rows = rep(TRUE, length(values)), probability = 1, include = TRUE) {
  rows <- rows & is.finite(values)
  point <- vapply(parts, function(part) part$law$distribution == "point", NA)
  at <- vapply(parts[point], function(part) part$law$lower * part$multiplier, 0)
  near <- values
  constant <- attr(parts, "constant")
  if (!is.null(constant) && length(values) && any(point)) near <- constant(draws)
  on <- lapply(at, function(x) rows & !is.na(near) & abs(near - x) <= 1e-9 * max(1, abs(x)))
  cases <- lapply(seq_along(parts), function(k) {
    part <- parts[[k]]
    if (point[k]) {
      return(.scalar_case(NULL, part$law, on[[sum(point[seq_len(k)])]], probability * part$mass, include, slope = part$multiplier))
    }
    info <- if (!is.null(part$closed)) part$closed else
      list(derived = part$law, limits = part$multiplier * c(part$law$lower, part$law$upper), multiplier = part$multiplier)
    list(id = NULL, law = part$law, rows = Reduce(`&`, lapply(on, `!`), rows), probability = probability * part$mass, include = include,
         fixed = FALSE, projected = list(info = info, values = values))
  })
  cases
}

# Model and estimand in `.converted_parts()`.
.projected_target <- function(a, plan, field, name, standardized, block = 1L) {
  values <- .projected_values(a, block, field, standardized)
  list(weights = setNames(1, name), gate = name, term = name, component = "random",
       cases = .projected_cases(.projected_prior(plan, field, standardized), values, if (length(values)) .plan_draws(a, block, plan)), power = 1L, offset = 0)
}

# The draws of a quantity of one block
# Model and estimand in `.converted_parts()`.
.projected_values <- function(a, block, field, standardized) {
  if (is.null(a$draws)) return(numeric())
  values <- .random_quantities(a, standardized, coding = if (grepl("{", field, fixed = TRUE)) "raw" else "effects")
  column <- paste0(if (length(a$mv$blocks) > 1L) paste0(names(a$mv$blocks)[block], ": "), field)
  if (!column %in% colnames(values)) {
    .density_stop(paste0("The random effects have no ", field, " in ", if (standardized) "standardized" else "original",
                         " units. Use standardized_coefficients = ", !standardized, "."), kind = "method")
  }
  values[, column]
}

# The cases of the common SD of a block turned into those of an SD that mixes the SDs of several coefficients.
# If the moderators divide the total with the common SD, its prior and the shares behind the SD can depend on
# the same parameters, and both are taken at the same draws.
# Model and estimand in `.converted_parts()` and `.divided_part()`.
.converted_cases <- function(cases, a, block, plan, quantity, values) {
  do.call(c, lapply(cases, function(s) {
    if (s$fixed && s$shift == 0) return(list(s))
    if (inherits(s$law, "budget_law") && identical(s$law$id, a$budget$id)) {
      ids <- if (length(a$mv$components)) a$mv$component_plan$ids[[block]] else names(plan$laws)
      s <- .divided_unit_part(s, a, unname(ids), function(draws) {
        weights <- BayesTools::bt_covariance_at(plan, .plan_draws(a, block, plan, draws))$weights
        log(BayesTools::bt_random_values(quantity, function(left, right) .covariance_product(weights, plan$pairs, left, right)))
      })
      info <- list(law = s$law, slope = s$slope, shift = 0, root = FALSE, limits = c(0, Inf), multiplier = s$slope, behind = .fitted_sds(plan, quantity, TRUE))
      return(list(list(id = NULL, law = s$law, rows = s$rows & is.finite(values), probability = s$probability, include = s$include,
                       fixed = FALSE, projected = list(info = info, values = values))))
    }
    if (!is.null(s$scale_shift) || s$shift != 0 && s$slope != 0) .unsupported("The prior of this random-effect SD")
    splits <- Filter(Negate(is.null), c(list(s$split, s$secondary), s$additional))
    fractions <- lapply(splits, function(part) if (isTRUE(part$reverse)) .complement_fraction(part$law) else part$law)
    fixed <- s$slope == 0
    parts <- .converted_parts(plan, quantity, if (fixed) prior("point", list(s$shift)) else s$law, if (fixed) 1 else s$slope, fractions)
    .projected_cases(parts, values, if (length(values)) .plan_draws(a, block, plan), s$rows, s$probability, s$include)
  }))
}

# Tail probabilities and the density of a projected quantity
# Model and estimand in `.converted_parts()`.
.projected_probability <- function(info, at) {
  if (!is.null(info$derived)) {
    p <- .derived_values(info$derived, at / info$multiplier)
    p$density <- p$density / abs(info$multiplier)
    return(p)
  }
  if (!info$root) return(BayesTools::bt_law_probability(info$law, at, info$slope, info$shift))
  if (at < 0) return(list(density = 0, below = 0, above = 1, atom = 0))
  p <- BayesTools::bt_law_probability(info$law, at^2)
  p$density <- if (at == 0) {
    shapes <- info$law$parameters
    if (shapes$alpha == .5) 2 / beta(.5, shapes$beta) else 0
  } else 2 * at * p$density
  p
}

# A test of an SD that mixes several SDs against zero needs models without the random effect, as the
# density of this prior is not resolved there.
# Model and estimand in `.converted_parts()`.
.refuse_converted_zero <- function(cases, label) {
  behind <- lapply(cases, function(s) if (is.null(s$projected$info$derived)) s$projected$info$behind else s$projected$info$derived$behind)
  mixed <- lengths(behind) > 0L
  absent <- vapply(cases, function(s) s$slope == 0 && s$shift == 0 && is.null(s$projected), NA)
  if (!any(mixed) || any(absent)) return(invisible())
  behind <- behind[[which(mixed)[1L]]]
  .density_stop(paste0(label, " is zero in original units only if all of ", paste(behind$names, collapse = ", "), " are zero in the units of the fit. ",
                       if (behind$shared) "These SDs divide the heterogeneity of the random effect. Compare the models with and without the random effect instead." else
                         "Test these with standardized_coefficients = TRUE."), kind = "method")
}
