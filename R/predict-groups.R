# Groups of new rows in `predict(newdata = )` at cluster or estimate depth. A fitted
# group keeps its effect. NA, a missing column and unknown labels are new groups.

# The deepest level whose effects have labels in the data: all blocks of a random
# formula, the clusters, or none.
# Model and estimand in `predict.brma()`.
.declared_depth <- function(a) {
  if (length(a$mv$blocks)) "estimate" else if (a$multilevel) "cluster" else "marginal"
}

# New rows can keep only effects that their labels identify.
# Model and estimand in `predict.brma()`.
.check_linked <- function(a, data, type, depth) {
  if (isTRUE(data)) .invalid("newdata = TRUE requires conditioning_depth = \"marginal\".")
  if (type == "location") .unsupported("A fitted location with 'newdata'", "Use type = \"estimate\" with conditioning_depth = \"declared\".")
  if (depth == "estimate" && !length(a$mv$blocks)) {
    .unsupported("Estimate depth with 'newdata'", c("The estimates of this model have no labels that 'newdata' could name.",
                 sprintf("Use type = \"estimate\" or \"response\" with conditioning_depth = \"%s\", or omit 'newdata'.", .declared_depth(a))))
  }
}

.warn_marginal <- function(message) warning(warningCondition(message, class = "RoBMA_marginal_groups", call = NULL))

.check_identifiers <- function(x) {
  if (!is.atomic(x) || !is.null(dim(x))) .invalid("Invalid grouping identifier.")
  x
}

# Does a label in the new rows name a fitted group?
.names_fitted_groups <- function(a, data) {
  if (!length(a$mv$blocks)) {
    ids <- if (a$multilevel) .cluster_identifiers(a, data)
    return(!is.null(ids) && any(BayesTools::bt_group_text(ids) %in% a$cluster_key))
  }
  any(vapply(a$mv$prediction_groups[names(a$mv$blocks)], function(spec) {
    if (!all(spec$columns %in% intersect(names(data), names(a$raw_data)))) return(FALSE)
    keys <- lapply(list(data, a$raw_data), function(rows) {
      for (name in spec$columns) {
        .check_identifiers(rows[[name]])
        if (!is.null(spec$R)) rows[[name]] <- .fitted_labels(rows[[name]], a$raw_data[[name]], name)
      }
      BayesTools::bt_group_key(rows, spec$columns)
    })
    any(keys[[1L]] %in% keys[[2L]])
  }, NA))
}

# Kernels of one block for the design rows `Z`, one per coefficient pair.
# Model and estimand in `.prediction_geometry()`.
.design_kernels <- function(R, plan, Z) {
  if (is.null(plan)) return(list(R))
  lapply(seq_len(nrow(plan$pairs)), function(m) {
    left <- plan$pairs[m, 1L]
    right <- plan$pairs[m, 2L]
    term <- tcrossprod(Z[, left], Z[, right])
    if (left != right) term <- term + t(term)
    R * term
  })
}

.match_groups <- function(data, columns, fitted) {
  tryCatch(BayesTools::bt_match_groups(data, columns, fitted),
           BayesTools_invalid_group = function(e) .invalid(conditionMessage(e)))
}

# The labels `x` as the fitted rows write them: 60 seconds are "1" if the fitted
# times are in minutes, and "1e+02" is the fitted "100".
.fitted_labels <- function(x, fitted, name) {
  .check_identifiers(x)
  if (inherits(x, "difftime") && inherits(fitted, "difftime")) units(x) <- units(fitted)
  if (inherits(x, "POSIXct") && inherits(fitted, "POSIXct")) attr(x, "tzone") <- attr(fitted, "tzone")
  known <- levels(.group_factor(fitted, name))
  label <- if (is.double(x) && !is.object(x)) BayesTools::bt_group_text(x) else as.character(factor(x))
  same <- match(BayesTools::bt_group_text(label), BayesTools::bt_group_text(known))
  label <- ifelse(is.na(same), label, known[same])
  factor(label, levels = unique(c(known[known %in% label], label[!is.na(label)])))
}

# The groups of new rows under a known covariance, with the labels of the fitted rows.
# Model and estimand in `.prediction_geometry()`.
.related_group <- function(a, spec, data) {
  for (name in Reduce(intersect, list(spec$columns, names(data), names(a$raw_data)))) {
    data[[name]] <- .fitted_labels(data[[name]], a$raw_data[[name]], name)
  }
  .prediction_group(spec, data)
}

# The analysis whose new rows take the covariance of their groups from `R`, which has
# the fitted groups and new ones. As in the fit, it is a matrix or a list by block. Only
# the groups of the fit and of the new rows matter: a distant one can have a
# negative variance under "cov0".
# Model and estimand in `.linked_effects()`.
.extend_groups <- function(a, R, data) {
  groups <- a$mv$prediction_groups
  keys <- names(groups)[!vapply(groups, function(spec) is.null(spec$R), NA)]
  if (!length(keys)) .invalid("'R' extends the known covariance 'R' of the fit, which this model does not have.")
  if (is.matrix(R) && length(keys) == 1L) R <- setNames(list(R), keys)
  if (!is.list(R) || !length(R) || is.null(names(R)) || anyDuplicated(names(R)) || !all(names(R) %in% keys)) {
    .invalid(sprintf("Supply 'R' as a list of matrices with the names of the fit: %s.", paste(keys, collapse = ", ")))
  }
  a <- as.list.environment(a, all.names = TRUE)
  for (key in names(R)) {
    spec <- groups[[key]]
    # a group without variation has no effect
    K <- .check_group_covariance(R[[key]], positive = FALSE)
    fitted <- .check_group_covariance(spec$R)
    # the rows of the fitted groups in both matrices
    group <- a$mv$terms[[key]]
    rows <- .covariance_rows(group, rownames(K))
    used <- .covariance_rows(group, rownames(fitted))
    absent <- levels(group)[is.na(rows)]
    if (length(absent)) .invalid(sprintf("'R' has no row for the fitted group \"%s\".", absent[1L]))
    if (!is.null(spec$fitted_tuples)) names(spec$fitted_tuples) <- rows
    spec$R <- K
    complete <- all(spec$columns %in% names(data)) && !anyNA(data[spec$columns])
    new <- if (complete) .covariance_rows(.related_group(a, spec, data), rownames(K))
    keep <- unique(c(rows, new[!is.na(new)]))
    K <- .scale_group_covariance(K[keep, keep, drop = FALSE], spec$scaling, fitted)
    rows <- match(rows, keep)
    old <- .scale_group_covariance(fitted, spec$scaling)[used, used, drop = FALSE]
    if (any(abs(K[rows, rows, drop = FALSE] - old) > 1e-8 * max(diag(old)))) {
      .invalid("'R' must have the covariances of the fit for the fitted groups.")
    }
    .check_semidefinite(K)
    if (!is.null(spec$fitted_tuples)) names(spec$fitted_tuples) <- rows
    spec$R <- K
    spec$scaled <- TRUE
    a$mv$prediction_groups[[key]] <- spec
  }
  a
}

.check_group_rows <- function(group, R) {
  outside <- levels(group)[is.na(.covariance_rows(group, rownames(R)))]
  if (length(outside)) {
    .invalid(sprintf("The group covariance has no row for \"%s\". Supply a matrix of the fitted and the new groups in 'R'.", outside[1L]))
  }
}

# The groups of one block for the fitted rows followed by the new rows, and the
# group covariance split into `kernel`, the part that the fitted groups explain at the
# new rows, and `fresh`, the covariance that is left.
# Model and estimand in `.linked_effects()`.
.joint_groups <- function(a, spec, data) {
  fitted <- a$raw_data
  if (!all(spec$columns %in% names(fitted))) .unsupported("Fitted grouping labels")
  n <- nrow(fitted)
  old <- seq_len(n)
  new <- n + seq_len(nrow(data))
  if (is.null(spec$R)) {
    keys <- BayesTools::bt_group_key(fitted, spec$columns)
    levels <- unique(keys)
    group <- c(match(keys, levels), .match_groups(data, spec$columns, levels))
    kernel <- outer(group, group, "==") * 1
    known <- group[new] <= length(levels)
    fresh <- kernel[new, new, drop = FALSE] * outer(!known, !known)
  } else {
    joint <- lapply(setNames(spec$columns, spec$columns), function(name) {
      if (is.null(data[[name]]) || anyNA(data[[name]])) .invalid(paste("Known R requires the grouping identifiers", name))
      c(as.character(.group_factor(fitted[[name]], name)), as.character(.fitted_labels(data[[name]], fitted[[name]], name)))
    })
    group <- .prediction_group(spec, as.data.frame(joint, optional = TRUE))
    .check_group_rows(group, spec$R)
    kernel <- .group_kernel(group, spec$R, spec$scaling, isTRUE(spec$scaled))
    group <- as.integer(group)
    known <- group[new] %in% group[old]
    first <- which(!duplicated(group[old]))
    cross <- kernel[first, new, drop = FALSE]
    fresh <- kernel[new, new, drop = FALSE] - crossprod(cross, .pseudoinverse(kernel[first, first, drop = FALSE]) %*% cross)
    # the products differ by rounding between the triangles
    fresh <- (fresh + t(fresh)) / 2
    fresh[known, ] <- 0
    fresh[, known] <- 0
    fresh[abs(fresh) < 1e-10 * max(diag(kernel))] <- 0
  }
  kernel[new, new] <- kernel[new, new, drop = FALSE] - fresh
  list(group = group, kernel = kernel, fresh = fresh, linked = colSums(kernel[old, new, drop = FALSE] != 0) > 0)
}

.pseudoinverse <- function(M) {
  eig <- eigen(M, symmetric = TRUE)
  keep <- eig$values > 1e-10 * max(eig$values, 0)
  Q <- eig$vectors[, keep, drop = FALSE]
  tcrossprod(sweep(Q, 2L, eig$values[keep], "/"), Q)
}

# Separate the contributions of fitted groups from those of new groups. `joint`
# has the kernels of the fitted rows and of the part of the new rows that they
# explain, `fresh` the kernels of the rest.
# Model and estimand in `.linked_effects()`.
.linked_geometry <- function(a, data) {
  n <- length(a$y)
  keys <- names(a$mv$blocks)
  joint <- fresh <- groups <- blocks <- list()
  linked <- matrix(FALSE, nrow(data), length(keys))
  for (j in seq_along(keys)) {
    spec <- a$mv$prediction_groups[[keys[j]]]
    if (is.null(spec)) .invalid("A fitted grouping declaration is unavailable.")
    group <- .joint_groups(a, spec, data)
    linked[, j] <- group$linked
    plan <- .effect_plan(a, j)
    old <- if (!is.null(plan)) .prediction_design(plan, spec, a$raw_data)
    Z <- if (!is.null(plan)) .prediction_design(plan, spec, data)
    joint <- c(joint, .design_kernels(group$kernel, plan, rbind(old, Z)))
    fresh <- c(fresh, .design_kernels(group$fresh, plan, Z))
    groups[[keys[j]]] <- group$group[n + seq_len(nrow(data))]
    blocks[[keys[j]]] <- group$fresh
  }
  owner <- .block_owner(a)
  if (length(joint) != length(owner)) .invalid("The fitted covariance basis is incomplete.")
  list(joint = list(groups = groups, kernel = joint, owner = owner), linked = linked,
       fresh = list(groups = groups, kernel = fresh, owner = owner, blocks = blocks))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Effects of fitted groups at new rows
#'
#' Draws the contributions of fitted groups to `predict(newdata = )` in models
#' with random formulas.
#'
#' @section Model and estimand of linked rows:
#' At a posterior draw let the contributions of block \eqn{j} at the fitted
#' rows \eqn{f} and the new rows \eqn{*} be jointly \eqn{N(0,D_jM_jD_j)}
#' as in `.prediction_random()`. The target is the law of
#' \eqn{u_*=\sum_j u_{j*}} given the fitted estimates \eqn{y=c+\sum_j u_{jf}+e},
#' \eqn{e\sim N(0,V)}. Without a known covariance, a row whose group is new has no part here. With a
#' known group covariance \eqn{R} the part of a group without fitted rows is
#' \eqn{R_{*f}R_{ff}^{-1}} times the coefficients of the fitted groups. For a
#' singular \eqn{R_{ff}} the inverse is the pseudoinverse.
#'
#' @section Derivation:
#' 1. Blocks retained by a selection model or sampled with the clusters are
#'    known at the fitted rows and belong to \eqn{c}. For the others put
#'    \eqn{r=y-c}, \eqn{G=\sum_j \mathrm{Cov}(u_{jf})} and
#'    \eqn{C=\sum_j \mathrm{Cov}(u_{j*},u_{jf})}. Selection weights and
#'    normalizers depend on \eqn{y} and \eqn{c} alone and cancel.
#' 2. Draw \eqn{(u'_f,u'_*)} from the joint prior and \eqn{e'\sim N(0,V)}. Then
#'    \deqn{u_*=u'_*+C(G+V)^{-1}(r-u'_f-e')}
#'    has mean \eqn{C(G+V)^{-1}r} and covariance
#'    \eqn{\mathrm{Var}(u_*)-C(G+V)^{-1}C^T}, the Gaussian conditional law.
#'    `C_rm_mv_block_score` solves the system in each independent set of rows.
#' 3. A known block has \eqn{r=u_{jf}} and \eqn{V=0}. With one effect per group
#'    the new contribution is that of a fitted row times the ratio of their
#'    SDs. Otherwise use the pseudoinverse of \eqn{M_{j,ff}}, which
#'    keeps the uncertainty of coefficients that the fitted rows do not identify.
#' 4. With a known group covariance the coefficients of a group without fitted rows
#'    are \eqn{b_*=R_{*f}R_{ff}^{-1}b_f+w}, where \eqn{w} has group
#'    covariance \eqn{R_{**}-R_{*f}R_{ff}^{-1}R_{f*}} and is independent of the
#'    fitted groups. `.joint_groups()` puts the first part here, and the caller
#'    draws \eqn{w} as a new effect. `.extend_groups()` takes an extended \eqn{R}. Its part for
#'    the fitted groups must equal the fitted one, so their law does not change.
#' 5. Without sampling errors, \eqn{V=0}, use the pseudoinverse of \eqn{G} if it is
#'    singular. The residuals lie in its range.
#'
#' @section What must not change:
#' Rows of one fitted group share one draw. The law of a row does not depend on the
#' other new rows. Coefficients that no fitted row informs keep their
#' prior. Condition on all integrated blocks
#' at the fitted rows, also on those without a new row.
#'
#' @section Decisions:
#' 2026-12-31-groups-in-new-data, 2027-01-01-extended-group-covariance,
#' 2027-01-01-unknown-labels-are-new-groups
#'
#' @section Checks:
#' * `tests/testthat/test-prediction-groups.R`
#'
#' @param a Prepared analysis.
#' @param geometry Result of `.linked_geometry()`.
#' @param tau Shared or component scales at the new rows.
#' @return A draw by new row matrix.
#' @noRd
.linked_effects <- function(a, geometry, tau) {
  linked <- geometry$linked
  S <- nrow(a$draws)
  n <- length(a$y)
  new <- n + seq_len(nrow(linked))
  result <- matrix(0, S, nrow(linked))
  if (!any(linked)) return(result)
  weights <- .mv_weights(a, a$draws)
  scales <- .prediction_scales(a)
  sds <- lapply(seq_len(ncol(linked)), function(j) cbind(.block_sd(scales, j), .block_sd(tau, j)))
  source <- .fitted_sources(a)
  known <- which(vapply(names(a$mv$blocks), function(key) !is.null(source$known[[key]]), NA))
  for (j in known[colSums(linked[, known, drop = FALSE]) > 0]) {
    result <- result + .known_block_effects(a, geometry, j, source$known[[names(a$mv$blocks)[j]]], sds[[j]], weights)
  }
  integrated <- setdiff(seq_len(ncol(linked)), known)
  columns <- which(geometry$joint$owner %in% integrated)
  cross <- Reduce("+", lapply(geometry$joint$kernel[columns], function(K) abs(K[-new, new, drop = FALSE])), init = matrix(0, n, length(new)))
  network <- Reduce("+", lapply(geometry$joint$kernel[columns], function(K) abs(K[-new, -new, drop = FALSE])), init = abs(source$V))
  parts <- Filter(function(rows) any(cross[rows, ] != 0), .dependency_blocks(network))
  fitted <- sort(as.integer(unlist(parts)))
  keep <- c(fitted, new)
  joint <- geometry$joint
  joint$kernel <- lapply(joint$kernel, function(K) K[keep, keep, drop = FALSE])
  sds <- lapply(sds, function(sd) sd[, keep, drop = FALSE])
  prior <- .prediction_random(a, joint, sds, integrated)
  # Without a fitted row that informs these effects their prior remains.
  if (!length(fitted)) return(result + prior)
  at <- seq_along(fitted)
  V <- source$V[fitted, fitted, drop = FALSE]
  residual <- source$residual[, fitted, drop = FALSE] - prior[, at, drop = FALSE] - .gaussian_rows(S, V)
  result <- result + prior[, -at, drop = FALSE]
  active <- which(Reduce("|", lapply(columns, function(l) weights[, l] != 0 & rowSums(sds[[joint$owner[l]]]) > 0)))
  if (!length(active)) return(result)
  sds <- lapply(sds, function(sd) sd[active, , drop = FALSE])
  shift <- .covariance_shift(residual[active, , drop = FALSE], V, joint$kernel[columns], weights[active, columns, drop = FALSE],
                             sds, joint$owner[columns], lapply(parts, match, fitted), active, -at)
  result[active, ] <- result[active, , drop = FALSE] + shift
  result
}

# C(G + V)^{-1} times the residuals at the first rows of the kernels. `target`
# selects the columns of C, and `parts` are the independent sets of rows.
# Model and estimand in `.linked_effects()`.
.covariance_shift <- function(residual, V, kernels, weights, sds, owner, parts, draws, target) {
  double <- function(x) {
    storage.mode(x) <- "double"
    x
  }
  at <- seq_len(ncol(residual))
  roots <- lapply(sds, function(sd) double(sd[, at, drop = FALSE]))
  square <- lapply(kernels, function(K) double(K[at, at, drop = FALSE]))
  score <- 0 * residual
  for (rows in parts) {
    value <- .Call(C_rm_mv_block_score, double(residual[, rows, drop = FALSE]), double(V), square,
                   double(weights), roots, as.integer(owner), as.integer(rows))
    if (is.list(value) && identical(value$error, "precision") && all(V[rows, rows] == 0)) {
      value <- .exact_scores(residual[, rows, drop = FALSE], lapply(square, function(K) K[rows, rows, drop = FALSE]), weights,
                             lapply(roots, function(sd) sd[, rows, drop = FALSE]), owner)
    }
    if (is.list(value)) {
      if (identical(value$error, "precision")) .precision_unavailable(draws[value$draw], value$value)
      .unsupported("Unresolved conditional variance")
    }
    score[, rows] <- value
  }
  result <- 0
  for (l in seq_along(kernels)) {
    sd <- sds[[owner[l]]]
    result <- result + sd[, target, drop = FALSE] * weights[, l] *
      ((sd[, at, drop = FALSE] * score) %*% kernels[[l]][at, target, drop = FALSE])
  }
  result
}

# Scores of residuals without sampling errors. Rows that share all their effects
# have a singular covariance, and the residuals lie in its range.
# Model and estimand in `.linked_effects()`.
.exact_scores <- function(residual, kernels, weights, sds, owner) {
  for (i in seq_len(nrow(residual))) {
    G <- Reduce("+", lapply(seq_along(kernels), function(l) weights[i, l] * tcrossprod(sds[[owner[l]]][i, ]) * kernels[[l]]))
    residual[i, ] <- .pseudoinverse(G) %*% residual[i, ]
  }
  residual
}

# The blocks with known contributions at the fitted rows, and the residual and
# sampling covariance of the integrated blocks.
# Model and estimand in `.linked_effects()`.
.fitted_sources <- function(a) {
  mu <- .location(a)
  y <- matrix(a$y, nrow(mu), length(a$y), byrow = TRUE)
  if (!is.null(a$selection)) {
    frame <- .selection_frame(a, a$draws, mu, .tau_draws(a))
    return(list(known = frame$retained_blocks, residual = y - frame$location, V = frame$V))
  }
  known <- list()
  center <- .observed_location(a, mu)
  if (.selected(a) && a$multilevel) {
    cluster <- .cluster_location(a, a$draws, 0 * mu, .tau_draws(a))
    if (!is.null(a$mv$between)) known[[names(a$mv$blocks)[a$mv$between]]] <- cluster
    center <- center + cluster
  }
  list(known = known, residual = y - center, V = .sampling_cov(a))
}

# Model and estimand in `.linked_effects()`.
.known_block_effects <- function(a, geometry, j, value, sd, weights) {
  joint <- geometry$joint
  n <- ncol(value)
  new <- n + seq_len(nrow(geometry$linked))
  columns <- which(joint$owner == j)
  result <- matrix(0, nrow(value), length(new))
  sd_old <- sd[, -new, drop = FALSE]
  sd_new <- sd[, new, drop = FALSE]
  standard <- ifelse(sd_old > 0, value / sd_old, 0)
  if (is.null(.effect_plan(a, j)) && is.null(a$mv$prediction_groups[[names(a$mv$blocks)[j]]]$R)) {
    for (i in which(geometry$linked[, j])) {
      row <- which(joint$kernel[[columns]][-new, new[i]] != 0)[1L]
      result[, i] <- standard[, row] * sd_new[, i]
    }
    return(result)
  }
  kernels <- joint$kernel[columns]
  unit <- list(groups = joint$groups, kernel = joint$kernel, owner = joint$owner)
  prior <- .prediction_random(a, unit, lapply(joint$groups, function(x) 0 * sd + 1), j)
  for (rows in .dependency_blocks(Reduce("+", lapply(kernels, abs)))) {
    old <- rows[rows <= n]
    target <- rows[rows > n]
    if (!length(target)) next
    if (!length(old)) {
      # The fitted rows do not identify these coefficients.
      result[, target - n] <- sd_new[, target - n] * prior[, target]
      next
    }
    for (i in seq_len(nrow(value))) {
      M <- Reduce("+", Map(function(K, w) w * K[rows, old, drop = FALSE], kernels, weights[i, columns]))
      score <- .pseudoinverse(M[seq_along(old), , drop = FALSE]) %*% (standard[i, old] - prior[i, old])
      result[i, target - n] <- sd_new[i, target - n] *
        (prior[i, target] + drop(M[-seq_along(old), , drop = FALSE] %*% score))
    }
  }
  result
}

# The contribution of a fitted cluster in models with `cluster`, standardized by
# its SD. New rows multiply it by their own SD.
# Model and estimand in `.linked_effects()`.
.fitted_cluster_effects <- function(a) {
  if (is.null(a$selection)) return(a$draws[, .auxiliary_names(a, "gamma"), drop = FALSE])
  mu <- .location(a)
  effect <- .selection_cluster(a, TRUE, TRUE)$mean - mu
  sd <- sqrt(.between_share(a, a$draws)) * .tau_draws(a)
  rows <- which(!duplicated(a$cluster))
  rows <- rows[order(a$cluster[rows])]
  effect <- effect[, rows, drop = FALSE]
  sd <- sd[, rows, drop = FALSE]
  ifelse(sd > 0, effect / sd, 0)
}

# The clusters of new rows in models with `cluster`. Fitted clusters come first.
# Model and estimand in `predict.brma()`.
.matched_clusters <- function(a, data, quiet = FALSE) {
  levels <- a$cluster_key[match(seq_len(max(a$cluster)), a$cluster)]
  name <- if (is.null(a$cluster_variable)) "cluster" else a$cluster_variable
  frame <- function(x) stats::setNames(data.frame(x), name)
  ids <- .cluster_identifiers(a, data)
  if (!quiet && is.null(ids) && is.null(a$cluster_variable)) {
    message("All rows are new clusters. The fitted clusters are no column of the data, so add their labels as the column 'cluster'.")
  }
  fitted <- BayesTools::bt_group_key(frame(levels), name)
  .match_groups(frame(if (is.null(ids)) rep(NA, nrow(data)) else ids), name, fitted)
}
