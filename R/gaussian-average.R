# Within a bias mixture, the unadjusted, PET and PEESE branches share
# one Gaussian likelihood. The ordinary graph updates still run.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Gaussian branches of a clustered bias average
#'
#' Selects an additional conditional update without changing the observation graph.
#'
#' @section Model and estimand of the Gaussian labels:
#' Given a label in \eqn{\{1,8,9\}}, use the normal sampling model
#' \eqn{y=X\beta+bs+Zu+\epsilon}, with a zero, PET or PEESE contribution
#' \eqn{bs}, Gaussian random effects and known sampling errors.
#'
#' @section Derivation:
#' 1. Require `.default_bias_set()` and the independent switched normals
#'    of `.average_location()`.
#' 2. Bind `.average_bias_nodes()` and `.average_scale_nodes()`.
#' 3. Use `.average_layout()` only when the complete marginal covariance
#'    and predictor have one of the supported forms.
#'
#' @section What must not change:
#' Labels outside this conditional set still have their graph updates. A missing declaration leaves all original transitions in place.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
#' @noRd
.gaussian_average <- function(spec, working) {
  if (!.default_bias_set(spec)) return(NULL)
  g <- .average_location(spec)
  if (is.null(g) || any(colSums(g$X != 0) == 0)) return(NULL)
  bias <- .average_bias_nodes(spec)
  scale <- .average_scale_nodes(spec, g$ids)
  if (is.null(bias) || is.null(scale)) return(NULL)
  .average_layout(spec, working, g, bias, scale)
}

.average_point <- function(law, x) identical(law$distribution, "point") && law$lower == x

.average_share <- function(model, id, b = 1) {
  law <- model$priors[[id]]
  identical(law$distribution, "beta") && law$lower == 0 && law$upper == 1 &&
    law$parameters$alpha == 1 && law$parameters$beta == b && is.null(model$nulls[[id]])
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Labels and slopes of the Gaussian mixture
#'
#' Identifies the prior coordinates of the two positive slopes.
#'
#' @section Model and estimand of the slope priors:
#' The two raw slopes have independent half-Cauchy laws with location
#' zero. The label selects at most one slope. Label masses need not be equal.
#'
#' @section Derivation:
#' 1. Check both half-lines and the nine positive prior weights.
#' 2. Return the categorical node followed by the two raw slope nodes in
#'    branch order. Their scales are read from the compiled priors.
#'
#' @section What must not change:
#' A truncated or shifted Cauchy has a different mixing law.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
#' @noRd
.average_bias_nodes <- function(spec) {
  positive <- function(branch) {
    law <- branch$law
    identical(law$distribution, "cauchy") && law$parameters$location == 0 && law$lower == 0 && law$upper == Inf
  }
  if (!all(vapply(spec$bias$branches[8:9], positive, TRUE)) ||
      length(spec$bias$prior) != 9L || any(spec$bias$prior <= 0)) return(NULL)
  bias <- Filter(function(site) site$role %in% c("branch", "bias_slope"), spec$bias_graph$samplers)
  if (length(bias) != 3L || bias[[1L]]$role != "branch") return(NULL)
  vapply(bias, function(site) site$node, "")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Heterogeneity switches of the Gaussian mixture
#'
#' Matches the graph to a half-normal SD with one switch or two components.
#'
#' @section Model and estimand of the SD and variance switches:
#' Given an underlying half-normal SD \eqn{\tau}, a single fair switch
#' controls the total variance or two independent switches control
#' \eqn{\tau^2 r} and \eqn{\tau^2(1-r)} for uniform share \eqn{r}.
#'
#' @section Derivation:
#' 1. Locate the raw `tau` site and verify its half-normal law.
#' 2. For one switch check its zero spike. For two, verify both point pairs,
#'    equal odds and the complementary paths in `.variance_tree()`.
#' 3. Require the complete set of switches to match these and the location terms.
#'
#' @section What must not change:
#' Keep the total live in the split representation. Never redistribute a closed component.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
#' @noRd
.average_scale_nodes <- function(spec, location) {
  model <- spec$model
  mv <- spec$mv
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
        !all(vapply(model$priors[ids], .average_point, TRUE, x = 1)) ||
        !all(vapply(model$nulls[ids], .average_point, TRUE, x = 0))) return(NULL)
    tree <- .variance_tree(spec, free)
    share <- if (is.null(plan)) "rho" else "topshare1"
    signs <- if (is.null(plan)) c(-1L, 1L) else c(1L, -1L)
    if (is.null(tree) || !.average_share(model, share) || !identical(unname(tree$shares), share) ||
        !identical(as.integer(tree$paths), signs) || !all(tree$weights == 1)) return(NULL)
    scale <- c(tau$node, model$gates[[ids[1L]]], share, model$gates[[ids[2L]]])
  } else {
    if (!.average_point(model$nulls$tau, 0) || is.null(tau$gate) || !isTRUE(model$inclusion[["tau"]] == .5)) return(NULL)
    scale <- c(tau$node, tau$gate)
  }

  if (!setequal(names(model$nulls), c(location, if (split_scale) ids else "tau"))) return(NULL)
  scale
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Sampling coordinates of a Gaussian average
#'
#' Builds the transformed outcome, predictor and innovation columns together.
#'
#' @section Model and estimand of the marginal sampling basis:
#' For known sampling covariance \eqn{V}, the marginal covariance is
#' \eqn{V+ZGZ^\top+B}. The sampled terms have covariance \eqn{G} and
#' \eqn{B} is the independent variance already integrated by the graph.
#'
#' @section Derivation:
#' 1. Bind the actual designs and groups from `.sampled_effects()`.
#'    Form `M` with the outcome, fitted columns and signed SE and squared SE.
#' 2. With sampled coefficient blocks and \eqn{B=0}, check the fixed,
#'    free or nested covariance bases. For \eqn{V=L^\top L}, transform every
#'    column including `Z` by \eqn{L^{-\top}}. The Jacobian is constant.
#' 3. For an intercept and \eqn{B=bI}, take `.average_blocks()` with
#'    \eqn{V=U\Lambda U^\top}. Rotate by \eqn{U^\top} to obtain independent
#'    variances \eqn{\Lambda_{ii}+b}. The absolute Jacobian is one.
#' 4. For diagonal sampling errors keep the row coordinates and bind the
#'    diagonal multipliers and sticks where required. Check the row and
#'    innovation counts and call `.average_resolved()` on the original scale.
#'
#' @section What must not change:
#' Every column must undergo the same transformation. A rotation must not mix separate groups or a general diagonal residual variance.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
#' @noRd
.average_layout <- function(spec, working, g, bias, scale) {
  model <- spec$model
  mv <- spec$mv
  selection <- spec$selection
  n <- length(spec$y)
  split_scale <- length(mv$switches) != 0L
  plan <- mv$component_plan
  unit <- function(id, b = 1) .average_share(model, id, b)

  # Columns are response, location design, two candidate slopes, then
  # random-effect designs. All undergo the same change of basis.
  M <- cbind(spec$y, g$X, spec$bias$sign * spec$se, spec$bias$sign * spec$se^2)
  blocks <- .sampled_effects(spec, function(id) .free_parameter(model, id))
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
          !all(vapply(model$priors[unlist(plan$ids)], .average_point, TRUE, x = .5))) return(NULL)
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
      if (!identical(mv$structure$type, "cs") || !.average_point(model$priors$correlation, .5)) return(NULL)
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
  nodes <- c(bias, g$nodes, unlist(model$gates[g$groups]), scale, z)
  list(type = type, nodes = unname(nodes), gates = as.integer(g$group), group = as.integer(group),
       second = as.integer(second), design = unname(M), variance = as.numeric(variance),
       diagonal = as.numeric(diagonal), sticks = as.character(sticks), component = component)
}

# Screen the response sum of squares and prior-scaled Gram pivots.
# For a unit prior precision, each pivot's relative cancellation is
# bounded by one plus the sum of all but the largest column norm squared.
# Drop that column before summing so that it cannot hide the rest.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Resolution of Gaussian gate scores
#'
#' Chooses whether to form the collapsed quadratic on the declared scale.
#'
#' @section Model and estimand of the score screen:
#' For response `y` and prior-scaled columns `X`, `low` bounds the
#' sampling variance below within each independent block. The test only
#' selects a sampler and never restricts a parameter.
#'
#' @section Derivation:
#' 1. Bound weighted squared norms by sums of row squares divided by `low`.
#'    Scale by the row count times machine precision for accumulation.
#' 2. A ridge pivot has a unit prior contribution. For a scaled column
#'    \eqn{x} and preceding columns \eqn{A}, its data part is
#'    \eqn{x^\top(I+AA^\top)^{-1}x\ge\|x\|^2/(1+\|A\|_F^2)}.
#'    Relative cancellation is therefore bounded both by one plus the
#'    column norm squared and by one plus the preceding sum of squares.
#' 3. Bound the smaller quantity by omitting the largest column before
#'    summing `sizes`. Compare both this sum and the response bound to
#'    the working tolerance \eqn{10^{-5}}.
#'
#' @section What must not change:
#' One large uncentred predictor need not cause cancellation. Removing it by subtraction can conceal the other columns.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
#' @noRd
.average_resolved <- function(y, X, low) {
  n <- length(y)
  if (length(low) != n || !all(is.finite(low) & low > 0) || nrow(X) != n || !ncol(X)) return(FALSE)
  scale <- n * .Machine$double.eps
  sizes <- scale * colSums(X^2 / low)
  all(is.finite(sizes)) && isTRUE(scale * sum(y^2 / low) <= 1e-5) &&
    sum(sizes[-which.max(sizes)]) <= 1e-5
}

# Use the same condition limit for whitening and rotation. For correlated
# rows it must cover the sampling variances as well as their correlations.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Independent blocks of sampling covariance
#'
#' Finds the basis for whitening or rotating the observed rows.
#'
#' @section Model and estimand of the sampling blocks:
#' Rows in different groups must have zero sampling covariance. A
#' correlated block `W` has positive eigenvalues, with minimum bounding
#' all variance directions below.
#'
#' @section Derivation:
#' 1. Split rows by `group` and reject cross-group entries.
#' 2. For a correlated block compare its smallest and largest eigenvalues.
#'    A ratio below \eqn{10^{-7}} leaves the original sampler in charge.
#' 3. Return the lower bounds and, when requested, the orthogonal bases for
#'    `.average_layout()`. Independent rows keep their own variance bounds.
#'
#' @section What must not change:
#' Apply the screen to the sampling covariance before adding any unknown variances.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
#' @noRd
.average_blocks <- function(V, group, rotate = FALSE) {
  if (is.null(V) || any(V[outer(group, group, "!=")] != 0)) return(NULL)
  rows <- split(seq_along(group), group)
  low <- diag(V)
  rotations <- list()
  for (j in seq_along(rows)) {
    h <- rows[[j]]
    W <- V[h, h, drop = FALSE]
    correlated <- any(W[row(W) != col(W)] != 0)
    if (!correlated && !rotate) next
    e <- tryCatch(eigen(W, symmetric = TRUE, only.values = !rotate), error = function(e) NULL)
    if (is.null(e) || any(!is.finite(e$values) | e$values <= 0)) return(NULL)
    if (correlated) {
      if (min(e$values) < 1e-7 * max(e$values)) return(NULL)
      low[h] <- min(e$values)
    }
    if (rotate) rotations[[j]] <- list(rows = h, values = e$values, vectors = e$vectors)
  }
  list(low = low, rotations = rotations)
}
