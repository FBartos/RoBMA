# Within a bias mixture, the unadjusted, PET and PEESE branches share
# one Gaussian likelihood. Collapse the sampled effects for this update
# only. The existing samplers still run on the full observation graph.
.gaussian_average <- function(spec, working) {
  if (!identical(spec$family, "normal") || !.default_bias_set(spec) ||
      !isTRUE(spec$averaged) || any(spec$selection$best)) return(NULL)
  g <- .average_location(spec)
  if (is.null(g) || any(colSums(g$X != 0) == 0)) return(NULL)
  model <- spec$model
  mv <- spec$mv
  selection <- spec$selection
  n <- length(spec$y)
  point <- function(law, x) identical(law$distribution, "point") && law$lower == x
  unit <- function(id, b = 1) {
    law <- model$priors[[id]]
    identical(law$distribution, "beta") && law$lower == 0 && law$upper == 1 &&
      law$parameters$alpha == 1 && law$parameters$beta == b && is.null(model$nulls[[id]])
  }
  positive <- function(branch) {
    law <- branch$law
    identical(law$distribution, "cauchy") && law$parameters$location == 0 && law$lower == 0 && law$upper == Inf
  }
  if (!all(vapply(spec$bias$branches[8:9], positive, TRUE)) ||
      length(spec$bias$prior) != 9L || any(spec$bias$prior <= 0)) return(NULL)
  bias <- Filter(function(site) site$role %in% c("branch", "bias_slope"), spec$bias_graph$samplers)
  if (length(bias) != 3L || bias[[1L]]$role != "branch") return(NULL)

  # One half-normal scale, with a spike at zero or two independently
  # switched components. In the latter case the scale itself stays live.
  tau <- Filter(function(site) identical(site$id, "tau") && !is.null(site$law), model$sites)
  if (length(tau) != 1L) return(NULL)
  tau <- tau[[1L]]
  law <- tau$law
  if (!identical(law$distribution, "normal") || law$lower != 0 || law$upper != Inf ||
      law$parameters$mean != 0 || !is.null(attr(law, "multiply_by", exact = TRUE))) return(NULL)
  split_scale <- length(mv$switches) != 0L
  plan <- mv$component_plan
  free <- function(id) .free_parameter(model, id)
  if (split_scale) {
    ids <- unname(mv$switches)
    if (!is.null(tau$gate) || length(ids) != 2L || anyDuplicated(ids) || length(plan$gates) ||
        !all(ids %in% names(model$gates)) || !all(model$inclusion[ids] == .5) ||
        !all(vapply(model$priors[ids], point, TRUE, x = 1)) ||
        !all(vapply(model$nulls[ids], point, TRUE, x = 0))) return(NULL)
    tree <- .variance_tree(spec, free)
    share <- if (is.null(plan)) "rho" else "topshare1"
    signs <- if (is.null(plan)) c(-1L, 1L) else c(1L, -1L)
    if (is.null(tree) || !unit(share) || !identical(unname(tree$shares), share) ||
        !identical(as.integer(tree$paths), signs) || !all(tree$weights == 1)) return(NULL)
    scale <- c(tau$node, model$gates[[ids[1L]]], share, model$gates[[ids[2L]]])
  } else {
    if (!point(model$nulls$tau, 0) || is.null(tau$gate) || !isTRUE(model$inclusion[["tau"]] == .5)) return(NULL)
    scale <- c(tau$node, tau$gate)
  }

  if (!setequal(names(model$nulls), c(g$ids, if (split_scale) ids else "tau"))) return(NULL)

  # Columns are response, location design, two candidate slopes, then
  # random-effect designs. All undergo the same change of basis.
  M <- cbind(spec$y, g$X, spec$bias$sign * spec$se, spec$bias$sign * spec$se^2)
  blocks <- .sampled_effects(spec, free)
  z <- unlist(lapply(blocks, function(b) as.vector(t(b$innovations))), use.names = FALSE)
  second <- sticks <- diagonal <- component <- variance <- NULL
  V <- spec$V
  if (length(blocks) && !length(selection$integrated)) {
    if (length(blocks) != 1L + split_scale || length(selection$retained) != length(blocks) ||
        !all(vapply(selection$coef_factor, function(a) isTRUE(a$diag_K) && isTRUE(a$unit_diag), TRUE))) {
      return(NULL)
    }
    Z <- blocks[[1L]]$design
    q <- ncol(Z)
    group <- blocks[[1L]]$group
    if (!q %in% 2:3) return(NULL)
    sampling <- .average_blocks(V, group)
    if (is.null(sampling)) return(NULL)
    low <- sampling$low
    if (split_scale) {
      type <- "nested"
      second <- blocks[[2L]]$group
      # Eliminating an inner group must leave every outer group intact.
      if (is.null(plan) || q != 2L || ncol(blocks[[2L]]$design) != 2L ||
          any(second != second[match(group, group)]) ||
          !all(vapply(mv$components, function(b) identical(b$type, "cs"), TRUE)) ||
          !identical(unname(lengths(plan$ids)), c(1L, 1L)) ||
          !all(vapply(model$priors[unlist(plan$ids)], point, TRUE, x = .5))) return(NULL)
      Z <- cbind(Z, blocks[[2L]]$design)
    } else if (unit("share1")) {
      type <- "correlation"
      r <- model$priors$correlation
      shape <- mv$structure$native_plan
      if (q != 2L || !identical(r$distribution, "uniform") || r$lower != -1 || r$upper != 1 ||
          !is.null(model$nulls$correlation) || !isTRUE(shape$variance_multiplier == 2) ||
          !identical(as.integer(shape$sd_index), 0:1) || !mv$structure$type %in% c("us", "hcs", "har")) {
        return(NULL)
      }
      scale <- c(scale, "share1", "correlation")
    } else {
      type <- "fixed"
      if (!identical(mv$structure$type, "cs") || !point(model$priors$correlation, .5)) return(NULL)
    }
    # The compiler can reduce a larger covariance design to the columns
    # used within each group. Check its actual merged covariance bases.
    target <- if (type == "correlation") c(1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1) else c(diag(q), 1 - diag(q))
    for (j in seq_along(blocks)) {
      if (!identical(as.numeric(model$data[[paste0("contextCK", j)]]), target)) return(NULL)
    }
    L <- tryCatch(chol(V), error = function(e) NULL)
    if (is.null(L)) return(NULL)
    M <- forwardsolve(t(L), cbind(M, Z))
  } else {
    q <- 1L
    variance <- spec$se^2
    low <- variance
    M <- cbind(M, 1)
    if (is.null(selection)) {
      if (!identical(working$loading, "clusterLoadingScalar") || !identical(working$predictor, "obsMean") ||
          !unit("rho") || (!is.null(V) && any(V[row(V) != col(V)] != 0))) return(NULL)
      group <- working$membership
      z <- working$innovations
      if (split_scale) {
        if (!is.null(plan) || !isTRUE(mv$between == 1L)) return(NULL)
        type <- "split"
      } else {
        if (!isTRUE(working$scale_share_mode == 1L)) return(NULL)
        type <- "cluster"
      }
    } else if (split_scale) {
      type <- "diagonal"
      if (is.null(plan) || !identical(as.integer(selection$retained), 1L) || is.null(selection$membership[[1L]]) ||
          !identical(working[["prec"]], "prec[]") || !identical(working$loading, "retScale1")) return(NULL)
      group <- blocks[[1L]]$group
      k <- length(selection$integrated)
      b <- mv$components[[2L]]
      if (k < 2L || !identical(b$type, "diag") || !isTRUE(b$variance_multiplier == k) ||
          !identical(as.integer(selection$owner), c(1L, rep(2L, k)))) return(NULL)
      sticks <- unname(plan$ids[[2L]])
      if (length(sticks) != k - 1L || !all(mapply(unit, sticks, (k - 1L):1L))) return(NULL)
      diagonal <- do.call(cbind, lapply(selection$kernels[selection$integrated], diag))
      if (any(diagonal < 0) || !identical(as.numeric(diagonal), as.numeric(model$data$selDiag))) return(NULL)
      variance <- diag(selection$known)
      low <- variance
    } else {
      type <- "cluster"
      if (!is.null(plan) || !identical(as.integer(selection$retained), 2L) ||
          !identical(as.integer(selection$integrated), 1L) || !unit("rho") ||
          is.null(selection$membership[[2L]]) || !isTRUE(working$scale_share_mode == 1L) ||
          !all(selection$kernels[[1L]] == diag(n))) return(NULL)
      V <- selection$known
      group <- blocks[[1L]]$group
      sampling <- .average_blocks(V, group, rotate = TRUE)
      if (is.null(sampling)) return(NULL)
      low <- sampling$low
      # A common unknown diagonal variance commutes with the rotation.
      for (e in sampling$rotations) {
        h <- e$rows
        variance[h] <- e$values
        M[h, ] <- crossprod(e$vectors, M[h, , drop = FALSE])
      }
    }
    if (!split_scale) {
      scale <- c(scale, "rho")
    } else {
      cuts <- model$data$cutoff
      if (length(cuts) != 5L) return(NULL)
      component <- list(mean = paste0(working$predictor, "[]"), precision = "prec[]",
                        observed = c(spec$y, spec$se, cuts, spec$bias$sign), weights = paste0("w[", 2:7, ",]"))
    }
    if (length(variance) != n || any(variance <= 0)) return(NULL)
  }
  X <- sweep(g$X, 2L, g$sd, "*")
  slope <- vapply(spec$bias$branches[8:9], function(b) b$law$parameters$scale, 0)
  X <- cbind(X, slope[1L] * spec$se, slope[2L] * spec$se^2)
  if (!.average_resolved(spec$y, X, low)) return(NULL)
  if (length(group) != n || length(z) != q * (max(group) + max(0L, second)) ||
      length(unlist(spec$latent$indices)) != length(z) ||
      !all(is.finite(c(M, variance, diagonal, component$observed)))) return(NULL)
  nodes <- c(vapply(bias, function(site) site$node, ""), g$nodes, unlist(model$gates[g$groups]), scale, z)
  list(type = type, nodes = unname(nodes), gates = as.integer(g$group), group = as.integer(group),
       second = as.integer(second), design = unname(M), variance = as.numeric(variance),
       diagonal = as.numeric(diagonal), sticks = as.character(sticks), component = component)
}

# Screen the response sum of squares and prior-scaled Gram pivots.
# For a unit prior precision, each pivot's relative cancellation is
# bounded by one plus the sum of all but the largest column norm squared.
# Drop that column before summing so that it cannot hide the rest.
.average_resolved <- function(y, X, low) {
  n <- length(y)
  if (length(low) != n || !all(is.finite(low) & low > 0) || nrow(X) != n || !ncol(X)) return(FALSE)
  scale <- n * .Machine$double.eps
  sizes <- scale * colSums(X^2 / low)
  all(is.finite(sizes)) && isTRUE(scale * sum(y^2 / low) <= 1e-5) &&
    sum(sizes[-which.max(sizes)]) <= 1e-5
}

# Check the rotation in units of each eigenvalue. An accurate decomposition
# on the original scale can still lose a low-variance direction. Adding a
# common nonnegative variance only reduces the relative covariance error.
.average_rotation <- function(W, e) {
  R <- tryCatch(chol(W), error = function(e) NULL)
  if (is.null(R)) return(FALSE)
  A <- sweep(R %*% e$vectors, 2L, sqrt(e$values), "/")
  isTRUE(norm(crossprod(A) - diag(nrow(W)), "I") <= 1e-10)
}

# The graph and the collapsed update factor the same covariance separately.
# Check conditioning on the correlation scale to allow unequal SEs.
.average_blocks <- function(V, group, rotate = FALSE) {
  if (is.null(V) || any(V[outer(group, group, "!=")] != 0)) return(NULL)
  rows <- split(seq_along(group), group)
  low <- diag(V)
  rotations <- list()
  for (j in seq_along(rows)) {
    h <- rows[[j]]
    W <- V[h, h, drop = FALSE]
    correlated <- any(W[row(W) != col(W)] != 0)
    if (correlated) {
      rc <- rcond(stats::cov2cor(W))
      if (!is.finite(rc) || rc < 1e-7) return(NULL)
    } else if (!rotate) next
    e <- tryCatch(eigen(W, symmetric = TRUE, only.values = !rotate), error = function(e) NULL)
    if (is.null(e) || any(!is.finite(e$values) | e$values <= 0)) return(NULL)
    if (correlated) {
      low[h] <- min(e$values)
      if (rotate && !.average_rotation(W, e)) return(NULL)
    }
    if (rotate) rotations[[j]] <- list(rows = h, values = e$values, vectors = e$vectors)
  }
  list(low = low, rotations = rotations)
}
