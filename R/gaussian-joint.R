.correlated_estimates <- function(spec) {
  length(spec$mv$blocks) > 0L || (!is.null(spec$V) && any(spec$V[row(spec$V) != col(spec$V)] != 0))
}

# Eligibility follows the model bindings emitted by bt_regression. In
# particular a group is one indicator even if its design has many columns.
# Returning NULL leaves the entire graph to the ordinary sampler factories.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Gaussian regression with an optional bias slope
#'
#' Selects a single Gaussian regression for a joint draw.
#'
#' @section Model and estimand of the single regression:
#' Conditional on the row precisions, the fitted mean is a regression
#' plus any sampled cluster effect and an optional PET or PEESE slope.
#'
#' @section Derivation:
#' 1. Require the response and row precisions of the independent Gaussian graph.
#' 2. Multiply the standard error or its square by the declared direction,
#'    zeroing exempt rows. Pass that column to `.gaussian_location()`.
#'
#' @section What must not change:
#' Do not interpret the precisions of a powered or correlated likelihood as independent rows.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
#' @noRd
.gaussian_joint_plan <- function(spec) {
  model <- spec$model
  policy <- spec$sampler_policy
  if (!inherits(model, "bt_model") || !identical(spec$family, "normal") ||
      identical(policy$sampler.joint, "off") || identical(policy$sampler.blocks, FALSE) ||
      !is.null(spec$selection) ||
      !is.null(spec$random_backend) || length(spec$random_monitors) ||
      !is.null(spec$component_scale) || !is.null(spec$mv$shared_sd) ||
      length(model$aliases) || length(model$modifiers)) return(NULL)

  # prec is the full Gaussian likelihood precision only in this branch.
  # A nontrivial power, a multivariate observation graph or another
  # retained source requires a different declaration.
  if (!is.null(spec$weights) && any(spec$weights != 1)) return(NULL)
  if (.correlated_estimates(spec)) return(NULL)
  # The slope of a single PET or PEESE model is one more location coordinate.
  slope <- NULL
  if (!is.null(spec$bias)) {
    if (length(spec$bias$kind) != 1L || !spec$bias$kind %in% c("PET", "PEESE") ||
        !any(vapply(spec$bias_graph$samplers, function(s) s$role == "bias_slope", TRUE))) return(NULL)
    slope <- spec$bias$sign * (!spec$bias$exempt) * spec$se^(if (spec$bias$kind == "PET") 1 else 2)
  }
  if (isTRUE(spec$multilevel)) {
    if (is.null(spec$cluster) || !length(spec$latent$indices$gamma) || !"rho" %in% names(model$priors)) {
      return(NULL)
    }
  } else if (length(spec$latent$laws)) return(NULL)

  if (!identical(as.numeric(model$data$y), as.numeric(spec$y))) return(NULL)
  .gaussian_location(spec, slope)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Location columns of the fitted regression
#'
#' Identifies coefficients and switches on the stored predictor basis.
#'
#' @section Model and estimand of the location block:
#' Write the fitted location as \eqn{o+X\beta}, with ungated constants in
#' \eqn{o}. Each free column has an independent normal prior with declared
#' mean and SD, possibly switched to zero with its term.
#'
#' @section Derivation:
#' 1. Match the fitted `X` to the stored design. Multiply the fixed
#'    columns by their prior point values to form `fixed_offset`.
#' 2. Keep the remaining columns in order. Match their identifiers to the
#'    active sites and assign the same `group` to all columns sharing a gate.
#' 3. Read `mean`, `sd` and `inclusion` from these bindings. Centering and
#'    contrasts are already in the fitted design.
#'
#' @section What must not change:
#' An excluded coefficient is zero. A fixed coefficient behind a switch is not a constant offset. Reject shared gates with outside descendants.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
#' @noRd
.gaussian_location <- function(spec, slope = NULL) {
  model <- spec$model
  policy <- spec$sampler_policy
  design <- model$design
  ids <- design$ids
  X <- model$data$X
  if (!length(ids) || !is.matrix(X) || !identical(X, unname(design$matrix)) ||
      ncol(X) != length(ids) || nrow(X) != length(spec$y) ||
      any(ids %in% model$structured$ids)) return(NULL)
  if (!all(ids %in% names(model$priors))) return(NULL)
  laws <- model$priors[ids]

  # Ungated points contribute their known linear predictor at every
  # iteration. A point behind a gate is a changing coefficient and cannot
  # be moved into the offset. Keep only the free columns in design order.
  fixed <- vapply(laws, function(x) {
    identical(x$distribution, "point") && is.null(attr(x, "multiply_by", exact = TRUE))
  }, logical(1), USE.NAMES = FALSE)
  index <- which(!fixed)
  if (!length(index) || any(ids[fixed] %in% names(model$nulls))) return(NULL)
  fixed_offset <- numeric(nrow(X))
  if (any(fixed)) {
    values <- vapply(laws[fixed], function(x) x$parameters$location, 0)
    fixed_offset <- as.vector(X[, fixed, drop = FALSE] %*% values)
    if (any(!is.finite(fixed_offset))) return(NULL)
    X <- X[, index, drop = FALSE]
    ids <- ids[index]
    laws <- laws[index]
  }
  normal <- function(x) {
    identical(x$distribution, "normal") && identical(x$lower, -Inf) && identical(x$upper, Inf) &&
      is.null(attr(x, "multiply_by", exact = TRUE))
  }
  if (!all(vapply(laws, normal, logical(1)))) return(NULL)
  slabs <- ids %in% names(model$nulls)
  zero <- function(x) identical(x$distribution, "point") && x$parameters$location == 0
  if (!all(vapply(model$nulls[ids[slabs]], zero, logical(1)))) return(NULL)

  keys <- unname(model$groups[ids])
  groups <- unique(keys[slabs])
  if (length(groups) && identical(policy$sampler.gates, FALSE)) return(NULL)
  gate_index <- match(groups, names(model$gates))
  group <- match(keys, groups, nomatch = 0L)
  # A shared gate outside this location block would have additional
  # likelihood or prior descendants missing from the collapsed score.
  if (anyNA(keys) || anyNA(gate_index) || any((group != 0L) != slabs) ||
      any(model$groups[!names(model$groups) %in% ids] %in% groups)) return(NULL)

  # Bind by the sites recorded at compilation, never by reconstructing
  # internal JAGS names. A shadowing term label cannot stand in for a slab.
  sites <- Filter(function(s) !is.null(s$law) && s$id %in% ids &&
                    (is.null(s$active) || identical(s$active, 1L)), model$sites)
  where <- match(ids, vapply(sites, function(s) s$id, ""))
  if (length(sites) != length(ids) || anyNA(where)) return(NULL)
  sites <- sites[where]
  for (j in seq_along(ids)) {
    expected <- if (slabs[j]) model$gates[[keys[j]]]
    if (!identical(sites[[j]]$gate, expected) || !identical(sites[[j]]$law, laws[[j]])) return(NULL)
  }
  nodes <- unname(vapply(sites, function(s) s$node, ""))
  list(ids = ids, index = index, nodes = nodes, groups = groups, gate_index = gate_index, group = group,
       mean = unname(vapply(laws, function(x) x$parameters$mean, 0)),
       sd = unname(vapply(laws, function(x) x$parameters$sd, 0)),
       inclusion = unname(model$inclusion[groups]), X = X, fixed_offset = fixed_offset, slope = slope)
}

# The averaged updates work with the declared nine-branch family and
# independent, equally likely switches for zero-centred normal slabs.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Common graph for the bias updates
#'
#' Identifies the part of the model shared by the two proposal families.
#'
#' @section Model and estimand of the bias family:
#' An averaged normal outcome has one of nine labels, with no bias,
#' six selection rules and two slope models in that order. Each retained
#' row enters once, with separate location and scale parameters.
#'
#' @section Derivation:
#' 1. Match the ordered labels and the observation and selection rules.
#' 2. Exclude scale regressions, divided totals and shared or multiplied
#'    parameters whose dependence the location conditional does not represent.
#'
#' @section What must not change:
#' Keep the existing sampler whenever the representation would omit a dependence.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
#' @noRd
.default_bias_set <- function(spec) {
  if (!identical(spec$family, "normal") || !isTRUE(spec$averaged) ||
      !isTRUE(spec$sampler_policy$sampler.blocks)) return(FALSE)
  labels <- c("none", rep("selection", 6), "PET", "PEESE")
  if (!identical(as.character(spec$bias$kind), labels) || any(spec$bias$exempt) ||
      any(spec$weights != 1) || any(spec$selection$best) || isTRUE(spec$selection$sampling)) return(FALSE)

  # The graph must separate location, scale and inclusion. A divided
  # total, a multiplier or a scale formula can couple these coordinates.
  model <- spec$model
  is.null(spec$budget) && is.null(spec$scale) && is.null(spec$component_scale) &&
    is.null(spec$random_backend) && is.null(spec$mv$shared_sd) && !length(spec$random_monitors) &&
    !length(model$aliases) && !length(model$modifiers) && is.null(model$gate_prior)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Switchable location terms of a bias average
#'
#' Checks the prior factors used when summing over models.
#'
#' @section Model and estimand of the location masks:
#' Each location group has a fair independent switch. Included coefficients
#' are independent zero-centred normals and excluded effects are zero.
#'
#' @section Derivation:
#' 1. Obtain the actual columns from `.gaussian_location()`.
#' 2. Require a switch on every column. For `k` switches each pattern then
#'    has the same mass \eqn{2^{-k}} and this factor cancels.
#'
#' @section What must not change:
#' The limit applies to switches. Multiple columns of a factor can share a switch.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
#' @noRd
.average_location <- function(spec) {
  g <- .gaussian_location(spec)
  if (is.null(g) || length(g$ids) != length(spec$model$design$ids) || any(g$mean != 0) ||
      any(g$group == 0L) || length(g$groups) > 12L || any(g$inclusion != .5)) return(NULL)
  g
}
