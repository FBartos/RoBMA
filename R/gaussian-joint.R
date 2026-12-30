.correlated_estimates <- function(spec) {
  length(spec$mv$blocks) > 0L || (!is.null(spec$V) && any(spec$V[row(spec$V) != col(spec$V)] != 0))
}

# Eligibility follows the model bindings emitted by bt_regression. In
# particular a group is one indicator even if its design has many columns.
# Returning NULL leaves the entire graph to the ordinary sampler factories.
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
.default_bias_set <- function(spec) {
  !is.null(spec$bias) && identical(as.character(spec$bias$kind), c("none", rep("selection", 6), "PET", "PEESE")) &&
    !any(spec$bias$exempt) && !any(spec$weights != 1) && is.null(spec$scale) && is.null(spec$component_scale) &&
    is.null(spec$random_backend) && is.null(spec$mv$shared_sd) && !length(spec$random_monitors) &&
    !length(spec$model$aliases) && !length(spec$model$modifiers) && is.null(spec$model$gate_prior) &&
    !isTRUE(spec$selection$sampling) && isTRUE(spec$sampler_policy$sampler.blocks)
}

.average_location <- function(spec) {
  g <- .gaussian_location(spec)
  if (is.null(g) || length(g$ids) != length(spec$model$design$ids) || any(g$mean != 0) ||
      any(g$group == 0L) || length(g$groups) > 12L || any(g$inclusion != .5)) return(NULL)
  g
}
