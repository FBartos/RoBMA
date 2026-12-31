# Alternate coordinate systems for the same random coefficient law.
# Release-level monitors are declared before assembling the observation
# graph. Never include these conditional children in the marginal bridge.
.block_controls <- function(settings, keys) {
  controls <- lapply(keys, function(key) {
    b <- settings$blocks[[key]]
    inherit <- function(name) if (!is.null(b[[name]])) b[[name]] else settings[[name]]
    mode <- inherit("parameterization")
    if (!is.null(mode) && (!is.character(mode) || length(mode) != 1L ||
        !mode %in% c("auto","centered","mean_centered","noncentered"))) {
      .invalid("Choose auto, noncentered, centered, or mean_centered random sampling.")
    }
    monitor <- inherit("monitor")
    levels <- inherit("new_levels")
    if (!inherits(monitor, "bt_monitor") || !inherits(levels, "bt_new_levels")) {
      .invalid("Use random_monitor and random_new_levels for random block policies.")
    }
    list(mode = mode, monitor = monitor, levels = levels)
  })
  setNames(controls, keys)
}

# See `.random_graph()` for equivalent block representations.
.random_backend <- function(spec) {
  mv <- spec$mv
  if (!length(mv$blocks)) return(NULL)
  controls <- mv$controls
  explicit <- vapply(controls, function(x) !is.null(x$mode) || x$monitor$coefficients, logical(1))
  if (!any(explicit)) return(NULL)
  if (.selected(spec)) return(.selection_backend(spec, controls))
  if (mv$singular) .invalid("Latent coefficient sampling needs nonsingular sampling errors.")
  if (mv$mode %in% c("latent", "whitened")) .invalid("Do not combine two sampling representation overrides.")
  for (j in seq_along(controls)) {
    control <- controls[[j]]
    key <- if (is.null(spec$component_scale)) "tau" else {
      spec$component_scale$roots[[spec$component_scale$block_root[j]]]$id
    }
    positive <- spec$priors[[key]]$upper > 0 && is.null(spec$nulls[[key]]) &&
      !length(mv$switches) && !any(diag(mv$blocks[[j]]) <= 0)
    if (is.null(control$mode) || identical(control$mode, "auto")) {
      K_j <- mv$blocks[[j]]
      diag_one_to_one <- !isTRUE(control$monitor$coefficients) &&
        anyDuplicated(mv$terms[[j]]) == 0L &&
        is.null(.effect_plan(spec, j)) &&
        length(which(.block_owner(spec) == j)) == 1L &&
        all(K_j[row(K_j) != col(K_j)] == 0)
      if (diag_one_to_one) {
        control$mode <- "marginal"
      } else {
        control$mode <- if (positive && anyDuplicated(mv$terms[[j]]) && is.null(spec$scale) &&
          is.null(spec$component_scale)) "centered" else "noncentered"
      }
    }
    if (!control$mode %in% c("noncentered", "marginal") && !positive) {
      .invalid("Centered random coefficients require an active, strictly positive SD.")
    }
    control$root <- key
    if (!is.null(spec$component_scale)) {
      root <- spec$component_scale$roots[[spec$component_scale$block_root[j]]]
      if (length(root$axis_ids)) control$root <- paste0(root$node,"[1]")
    }
    control$spread <- if (is.null(spec$component_scale)) "spread" else
      spec$component_scale$roots[[spec$component_scale$block_root[j]]]$node
    controls[[j]] <- control
  }
  if (all(vapply(controls, function(x) identical(x$mode, "marginal"), logical(1)))) return(NULL)
  controls
}

# In a centered chart the latent density at its mean grows as the
# scale approaches zero. Start a directly sampled SD in the interior
# of its prior before the first latent update. Extensions use saved state.
# See `.random_graph()` for centered SD initialization.
.centered_starts <- function(spec) {
  starts <- list()
  add_start <- function(id) {
    if (is.null(id) || !id %in% names(spec$model$priors)) return(invisible(NULL))
    node <- spec$model$bindings[[id]]
    site <- spec$model$sites[[node]]
    if (is.null(site) || !is.null(site$gate)) return(invisible(NULL))
    starts[[node]] <<- BayesTools::bt_quantile(site$law, .5)
  }
  for (j in seq_along(spec$random_backend)) {
    block <- spec$random_backend[[j]]
    if (!isTRUE(block$mode %in% c("centered","mean_centered"))) next
    add_start(block$root)
    if (!is.null(spec$component_scale)) {
      root <- spec$component_scale$roots[[spec$component_scale$block_root[j]]]
      for (id in root$axis_ids) add_start(id)
    }
  }
  starts
}

# See `.random_graph()` for the child to parent map.
.random_group_nesting <- function(child_group, n_child, parent_group) {
  parent_of <- lapply(split(parent_group, factor(child_group, levels = seq_len(n_child))), unique)
  if (any(lengths(parent_of) != 1L)) return(NULL)
  as.integer(unlist(parent_of, use.names = FALSE))
}

# See `.random_graph()` for the fixed design decomposition.
.random_mean_constant_map <- function(Z, X) {
  A <- qr.coef(qr(Z), X)
  A[is.na(A)] <- 0
  A <- matrix(A, nrow = ncol(Z), ncol = ncol(X))
  near <- abs(A - round(A)) <= 1e-12 * pmax(1, abs(A))
  A[near] <- round(A[near])
  residual <- X - Z %*% A
  scale <- pmax(1, apply(abs(X), 2L, max))
  list(map = A, residual = residual, in_span = apply(abs(residual), 2L, max) <= 1e-9 * scale)
}

# See `.random_graph()` for group-constant terms.
.random_mean_group_values <- function(X, group, n_groups) {
  rows <- split(seq_len(nrow(X)), factor(group, levels = seq_len(n_groups)))
  if (any(lengths(rows) == 0L)) return(NULL)
  constant <- all(vapply(rows, function(r) {
    base <- X[r[[1L]], , drop = FALSE]
    all(abs(X[r, , drop = FALSE] - base[rep(1L, length(r)), , drop = FALSE]) <=
          1e-12 * pmax(1, abs(base[rep(1L, length(r)), , drop = FALSE])))
  }, logical(1)))
  if (!constant) return(NULL)
  X[vapply(rows, `[[`, integer(1), 1L), , drop = FALSE]
}

# See `.random_graph()` for linear combinations in the latent mean.
.random_weighted_sum <- function(weights, expressions) {
  parts <- character()
  for (j in seq_along(weights)) {
    w <- weights[[j]]
    if (w == 0) next
    term <- if (w == 1) {
      expressions[[j]]
    } else if (w == -1) {
      paste0("-(", expressions[[j]], ")")
    } else {
      sprintf("%.17g * (%s)", w, expressions[[j]])
    }
    parts <- c(parts, term)
  }
  if (!length(parts)) return("0")
  out <- parts[[1L]]
  for (part in parts[-1L]) {
    out <- if (startsWith(part, "-")) paste0(out, " - ", substring(part, 2L)) else paste0(out, " + ", part)
  }
  out
}

# See `.random_graph()` for prior multipliers in the fixed predictor.
.random_fixed_contributions <- function(a) {
  ids <- a$design$ids
  nodes <- paste0("coefficient", seq_along(ids))
  contrib <- nodes
  for (j in seq_along(ids)) {
    id <- ids[j]
    mult <- attr(a$priors[[id]], "multiply_by", exact = TRUE)
    if (is.null(mult) && id %in% names(a$nulls)) mult <- attr(a$nulls[[id]], "multiply_by", exact = TRUE)
    if (!is.null(mult) && (!is.numeric(mult) || mult != 1)) {
      m <- if (is.character(mult)) mult else sprintf("%.17g", mult)
      contrib[j] <- sprintf("(%s) * %s", m, nodes[j])
    }
  }
  contrib
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Gaussian random blocks in the observation graph
#'
#' Generates conditional and partly marginalized likelihoods for multivariate
#' fits with explicit sampling or monitoring requests.
#'
#' @section Model and estimand of random coefficients and their contribution:
#' Given global parameters, stack each block's coefficients by group,
#' then by column. Independent blocks have \eqn{U_j\sim N(0,K_j\otimes C_j)},
#' where `K` is group covariance and `C` includes the coefficient shape
#' and any variance share. Write \eqn{g_j(i)} for group membership,
#' \eqn{Z_{ji}} for a design row and \eqn{d_{ji}} for its root SD predictor.
#' Conditional on these coefficients, \eqn{Y\sim N(m,V)} with
#' \deqn{m_i=X_i c+o_i+\sum_j d_{ji}Z_{ji} U_{j,g_j(i)}.}
#' Here \eqn{c} includes prior multipliers and \eqn{o_i} is the signed eligible
#' PET or PEESE shift. The marginal covariance adds, for each block,
#' \deqn{M^{(j)}_{il}=d_{ji}d_{jl}K_{j,g_j(i),g_j(l)} Z_{ji} C_j Z_{jl}^\top.}
#' Monitored coefficients are deviations at the root intercept \eqn{t_j}.
#'
#' @section Derivation:
#' 1. `.random_backend()` can integrate unmonitored one-to-one diagonal
#'    intercepts. For these `marg_blocks`, add \eqn{M^{(j)}} to `V`.
#'    Use reciprocal variances for independent outcomes, or the Cholesky
#'    factor of each dependency block. For residual \eqn{r} in a block of
#'    length \eqn{n} and covariance \eqn{LL^\top}, the log contribution is
#'    \deqn{-\tfrac12[n\log(2\pi)+2\sum_i\log L_{ii}+\|L^{-1}r\|^2].}
#' 2. In noncentered blocks `Raw` is standard normal. `Unit` is its
#'    image under a factor of \eqn{K\otimes C}. With diagonal `K` this
#'    factors by group, multiplying the coefficient factor by \eqn{\sqrt{K_{gg}}}.
#'    This construction also represents zero variance.
#' 3. For centered blocks sample `B` with mean `Mean` \eqn{a} and covariance
#'    \eqn{t^2(K\otimes C)} using the inverse as precision. Then
#'    `Unit` is \eqn{(B-a)/t}. For \eqn{q} coordinates the density of `B` is
#'    \eqn{t^{-q}p_U((B-a)/t)}, already normalized by the Gaussian node.
#'    This requires positive scale and nonsingular covariance. For independent
#'    SDs `.random_backend()` checks only the first, so a later zero can
#'    cause the covariance inversion to fail in JAGS.
#'    `.centered_starts()` requests `BayesTools::bt_quantile()` at
#'    probability \eqn{1/2} for directly sampled ungated SD laws.
#' 4. Ordinary centering uses \eqn{a=0}. Mean centering can move a fixed
#'    term into the mean by solving \eqn{X_T=ZA+E} with QR. Repeating
#'    \eqn{a=A c_T} across groups gives, for constant spread \eqn{t},
#'    \deqn{X_T c_T+t ZU=E c_T+ZB.}
#'    `residual_X` keeps \eqn{E}. A group-constant term can instead enter
#'    the intercept at its group value. A nested child can absorb the
#'    corresponding parent's `B` through the same design map. Resolve
#'    parents first and omit directly absorbed contributions once.
#' 5. Where direct absorption is unavailable, including varying SDs,
#'    keep the original predictor and use `spread` times `Unit`,
#'    subtracting the translated mean before scaling. `sampledMean`
#'    adds the bias shift once. Coefficient monitors return \eqn{tU} in
#'    either chart. Latent monitors return `B` for centered blocks and
#'    `Raw` for noncentered blocks.
#'
#' @section What must not change:
#' The group covariance and coefficient covariance act on different axes.
#' Keep the fitted predictor invariant under translation. The marginal
#' bridge integrates these random effects even when the graph samples them.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-random-backend.R`
#' * `tests/testthat/test-milestone3-compat.R`
#' * `tests/testthat/test-phase-ab-regressions.R`
#'
#' @param a Prepared model with resolved random blocks.
#' @return Graph code, constants, monitor bindings and working likelihood.
#' @noRd
.random_graph <- function(a) {
  mv <- a$mv
  data <- list()
  code <- character()
  monitor <- character()
  n_obs <- length(a$y)
  n_blocks <- length(mv$blocks)
  block_info <- lapply(seq_len(n_blocks), function(j) {
    kind <- a$random_backend[[j]]
    group <- as.integer(mv$terms[[j]])
    n_groups <- max(group)
    rows <- match(seq_len(n_groups), group)
    K <- mv$blocks[[j]][rows, rows, drop = FALSE]
    plan <- .effect_plan(a, j)
    Z <- if (is.null(plan)) matrix(1, length(group), 1L) else unname(plan$Z)
    pairs <- if (is.null(plan)) matrix(1L, 1, 2) else plan$pairs
    list(j = j, kind = kind, group = group, n_groups = n_groups, K = K,
         Z = Z, pairs = pairs, p = ncol(Z), size = ncol(Z) * n_groups)
  })

  # Resolve hierarchical linear absorption for mean_centered blocks in topological
  # order (nested parents before children), preserving partial column matches,
  # group-constant covariates, and any rounding residual so the semantic predictor
  # X %*% c + sum(Z_j %*% b_j) is unchanged.
  X <- unname(a$design$matrix)
  contrib <- .random_fixed_contributions(a)
  term_names <- unique(a$design$terms)
  term_cols <- lapply(term_names, function(t) which(a$design$terms == t))
  absorbed_term <- logical(length(term_names))
  residual_X <- matrix(0, n_obs, ncol(X))

  mc_indices <- which(vapply(block_info, function(b) identical(b$kind$mode, "mean_centered"), logical(1)))
  mc_order <- integer()
  if (length(mc_indices)) {
    m <- length(mc_indices)
    nested_in <- matrix(FALSE, m, m)
    for (ci in seq_len(m)) for (pi in seq_len(m)[-ci]) {
      child <- block_info[[mc_indices[ci]]]
      parent <- block_info[[mc_indices[pi]]]
      nested_in[ci, pi] <- !is.null(.random_group_nesting(child$group, child$n_groups, parent$group))
    }
    strict <- nested_in & !t(nested_in)
    rem <- seq_len(m)
    while (length(rem)) {
      ready <- rem[vapply(rem, function(idx) !any(strict[idx, setdiff(rem, idx)]), logical(1))]
      mc_order <- c(mc_order, mc_indices[ready[[1L]]])
      rem <- setdiff(rem, ready[[1L]])
    }
  }

  mean_exprs <- vector("list", n_blocks)
  absorbed_parent <- logical(n_blocks)
  direct_centered <- logical(n_blocks)
  direct_absorbed_term <- logical(length(term_names))

  for (j in mc_order) {
    b <- block_info[[j]]
    if (qr(b$Z)$rank < b$p) {
      .invalid("Mean centering requires a full-rank random-effect design.")
    }
    direct_j <- if (is.null(a$component_scale)) {
      is.null(a$scale)
    } else {
      length(a$component_scale$roots[[a$component_scale$block_root[j]]]$ids) == 0L
    }
    direct_centered[j] <- direct_j
    # Group-by-column matrix of location expressions for block j.
    loc_terms <- vector("list", b$size)
    loc_weights <- vector("list", b$size)
    add_loc <- function(g, c, w, expr) {
      if (w == 0) return(invisible(NULL))
      idx <- (g - 1L) * b$p + c
      loc_weights[[idx]] <<- c(loc_weights[[idx]], w)
      loc_terms[[idx]] <<- c(loc_terms[[idx]], expr)
    }
    absorbed_any <- FALSE
    ones_col <- which(vapply(seq_len(b$p), function(c) all(abs(b$Z[, c] - 1) <= 1e-12), logical(1)))
    k0 <- if (length(ones_col)) ones_col[[1L]] else NA_integer_

    for (ti in seq_along(term_names)) {
      if (if (direct_j) direct_absorbed_term[ti] else absorbed_term[ti]) next
      cols <- term_cols[[ti]]
      Xt <- X[, cols, drop = FALSE]
      cmap <- .random_mean_constant_map(b$Z, Xt)
      if (all(cmap$in_span)) {
        absorbed_term[ti] <- TRUE
        if (direct_j) direct_absorbed_term[ti] <- TRUE
        absorbed_any <- TRUE
        if (direct_j) residual_X[, cols] <- residual_X[, cols] + cmap$residual
        for (c in seq_len(b$p)) {
          for (ci in seq_along(cols)) {
            w <- cmap$map[c, ci]
            if (w != 0) {
              for (g in seq_len(b$n_groups)) add_loc(g, c, w, contrib[cols[ci]])
            }
          }
        }
      } else if (!is.na(k0)) {
        gv <- .random_mean_group_values(Xt, b$group, b$n_groups)
        if (!is.null(gv)) {
          absorbed_term[ti] <- TRUE
          if (direct_j) direct_absorbed_term[ti] <- TRUE
          absorbed_any <- TRUE
          for (g in seq_len(b$n_groups)) {
            for (ci in seq_along(cols)) {
              w <- gv[g, ci]
              if (w != 0) add_loc(g, k0, w, contrib[cols[ci]])
            }
          }
        }
      }
    }

    # Check if an earlier mean-centered parent block nests inside block j.
    # A direct-centered child (constant scale) enters sampledMean via its raw B
    # vector without subtracting blockMean, so it may ONLY absorb a parent that
    # is ALSO direct_centered (otherwise the parent's varying-scale Unit stays
    # in sampledMean and would be double-counted alongside its fixed mean).
    prior_mc <- mc_order[seq_len(match(j, mc_order) - 1L)]
    nested_non_direct <- list()
    for (pj in prior_mc) {
      if (absorbed_parent[pj]) next
      pb <- block_info[[pj]]
      parent_of <- .random_group_nesting(b$group, b$n_groups, pb$group)
      if (is.null(parent_of)) next
      pmap <- .random_mean_constant_map(b$Z, pb$Z)
      if (all(pmap$in_span) && max(abs(pmap$residual)) <= 1e-12) {
        if (direct_j && !direct_centered[pj]) {
          nested_non_direct[[length(nested_non_direct) + 1L]] <- list(pj = pj, pb = pb, parent_of = parent_of, pmap = pmap)
          next
        }
        if (direct_j && direct_centered[pj]) absorbed_parent[pj] <- TRUE
        absorbed_any <- TRUE
        pbase <- paste0("block", pj, "B")
        for (g in seq_len(b$n_groups)) {
          pg <- parent_of[g]
          for (c in seq_len(b$p)) {
            for (pc in seq_len(pb$p)) {
              w <- pmap$map[c, pc]
              if (w != 0) add_loc(g, c, w, sprintf("%s[%d]", pbase, (pg - 1L) * pb$p + pc))
            }
          }
        }
      }
    }
    if (!absorbed_any && direct_j && length(nested_non_direct)) {
      # No direct fixed term or constant-scale parent was available; center on
      # the varying-scale parent via Unit subtraction so nothing is duplicated.
      direct_centered[j] <- FALSE
      for (item in nested_non_direct) {
        absorbed_any <- TRUE
        pbase <- paste0("block", item$pj, "B")
        for (g in seq_len(b$n_groups)) {
          pg <- item$parent_of[g]
          for (c in seq_len(b$p)) {
            for (pc in seq_len(item$pb$p)) {
              w <- item$pmap$map[c, pc]
              if (w != 0) add_loc(g, c, w, sprintf("%s[%d]", pbase, (pg - 1L) * item$pb$p + pc))
            }
          }
        }
      }
    }

    if (!absorbed_any) {
      .invalid("Mean centering requires at least one matching fixed term or nested parent block.")
    }
    mean_exprs[[j]] <- vapply(seq_len(b$size), function(idx) {
      .random_weighted_sum(loc_weights[[idx]], loc_terms[[idx]])
    }, character(1))
  }

  # Build the observation predictor: when any block directly absorbs fixed terms,
  # omit those directly absorbed terms from the predictor (keeping unabsorbed
  # terms and any rounding residual) so absorbed coefficients truly center the
  # random block in JAGS.
  use_direct <- any(direct_absorbed_term)
  if (use_direct) {
    rem_X <- matrix(0, n_obs, ncol(X))
    for (ti in seq_along(term_names)) {
      cols <- term_cols[[ti]]
      if (!direct_absorbed_term[ti]) {
        rem_X[, cols] <- X[, cols, drop = FALSE]
      } else {
        rem_X[, cols] <- residual_X[, cols, drop = FALSE]
      }
    }
    keep_cols <- which(colSums(abs(rem_X)) > 0)
    if (length(keep_cols)) {
      data$remX <- rem_X[, keep_cols, drop = FALSE]
      eta <- paste(sprintf("%s * remX[i,%d]", contrib[keep_cols], seq_along(keep_cols)), collapse = " + ")
    } else {
      eta <- "0"
    }
  } else {
    eta <- "linear[i]"
  }

  marg_blocks <- integer()
  for (j in seq_len(n_blocks)) {
    b <- block_info[[j]]
    kind <- b$kind
    if (identical(kind$mode, "marginal")) {
      marg_blocks <- c(marg_blocks, j)
      next
    }
    K <- b$K
    Z <- b$Z
    group <- b$group
    pairs <- b$pairs
    p <- b$p
    size <- b$size
    base <- paste0("block", j)
    node <- function(id) paste0(base, id)
    centered <- kind$mode != "noncentered"
    diag_K <- all(K[row(K) != col(K)] == 0)
    if (!diag_K) data[[node("G")]] <- K
    if (!absorbed_parent[j]) {
      data[[node("Z")]] <- Z
      data[[node("Group")]] <- group
    }
    axes <- which(.block_owner(a) == j)
    matrix_ids <- matrix("0", p, p)
    matrix_ids[pairs] <- mv$expr[axes]
    matrix_ids[upper.tri(matrix_ids)] <- t(matrix_ids)[upper.tri(matrix_ids)]
    for (r in seq_len(p)) for (s in seq_len(p)) code <- c(code,
      sprintf("%s[%d,%d] <- (%s)", node("C"), r, s, matrix_ids[r, s]))
    if (centered) {
      if (inherits(try(chol(K), silent = TRUE), "try-error")) {
        .invalid("Centered random sampling needs a positive definite group covariance.")
      }
      means <- if (kind$mode == "mean_centered") mean_exprs[[j]] else rep("0", size)
      code <- c(code, sprintf("%s[%d] <- %s", node("Mean"), seq_len(size), means))
      if (diag_K) {
        # Independent groups: factor the Kronecker covariance per group so JAGS
        # inverts only a p x p matrix once instead of a dense (G*p) x (G*p) block.
        g_diag <- diag(K)
        if (p == 1L) {
          data[[node("Gdiag")]] <- g_diag
          code <- c(code,
            sprintf("for(g in 1:%d){ %s[g] ~ dnorm(%s[g], 1 / (%s[g] * %s[1,1] * %s^2)) }",
                    nrow(K), node("B"), node("Mean"), node("Gdiag"), node("C"), kind$root))
        } else {
          code <- c(code,
            sprintf("for(c1 in 1:%d){ for(c2 in 1:%d){ %s[c1,c2] <- %s[c1,c2] * %s^2 }}",
                    p, p, node("CovC"), node("C"), kind$root),
            sprintf("%s[1:%d,1:%d] <- inverse(%s[,])", node("PrecC"), p, p, node("CovC")),
            sprintf("for(g in 1:%d){ for(c in 1:%d){ %s[g,c] <- %s[(g-1)*%d+c] }}",
                    nrow(K), p, node("MeanMat"), node("Mean"), p))
          if (all(abs(g_diag - 1) <= 1e-12)) {
            code <- c(code,
              sprintf("for(g in 1:%d){ %s[g,1:%d] ~ dmnorm(%s[g,1:%d], %s[,]) }",
                      nrow(K), node("BMat"), p, node("MeanMat"), p, node("PrecC")))
          } else {
            data[[node("Gdiag")]] <- g_diag
            code <- c(code,
              sprintf("for(g in 1:%d){ for(c1 in 1:%d){ for(c2 in 1:%d){ %s[g,c1,c2] <- %s[c1,c2] / %s[g] }}",
                      nrow(K), p, p, node("PrecG"), node("PrecC"), node("Gdiag")),
              sprintf("  %s[g,1:%d] ~ dmnorm(%s[g,1:%d], %s[g,,]) }",
                      node("BMat"), p, node("MeanMat"), p, node("PrecG")))
          }
          code <- c(code,
            sprintf("for(g in 1:%d){ for(c in 1:%d){ %s[(g-1)*%d+c] <- %s[g,c] }}",
                    nrow(K), p, node("B"), p, node("BMat")))
        }
      } else {
        code <- c(code, sprintf("for(g in 1:%d){ for(h in 1:%d){", nrow(K), nrow(K)),
          sprintf("for(c1 in 1:%d){ for(c2 in 1:%d){", p, p),
          sprintf("%s[(g-1)*%d+c1,(h-1)*%d+c2] <- %s[g,h]*%s[c1,c2]*%s^2",
            node("Cov"), p, p, node("G"), node("C"), kind$root), "}}}}",
          sprintf("%s[1:%d,1:%d] <- inverse(%s[,])", node("Precision"), size, size, node("Cov")),
          if (size == 1L) sprintf("%s[1] ~ dnorm(%s[1], %s[1,1])", node("B"), node("Mean"), node("Precision")) else
            sprintf("%s[1:%d] ~ dmnorm(%s[], %s[,])", node("B"), size, node("Mean"), node("Precision")))
      }
      code <- c(code,
        sprintf("for(l in 1:%d){ %s[l] <- (%s[l] - %s[l]) / %s }",
                size, node("Unit"), node("B"), node("Mean"), kind$root))
    } else if (diag_K) {
      # Independent groups: avoid building a dense (G*p) x (G*p) Kronecker
      # covariance and running an O((G*p)^3) Cholesky per MCMC iteration.
      g_diag <- pmax(0, diag(K))
      unit_diag <- all(abs(g_diag - 1) <= 1e-12)
      if (p == 1L) {
        if (unit_diag) {
          code <- c(code,
            sprintf("for(g in 1:%d){ %s[g] ~ dnorm(0,1); %s[g] <- sqrt(%s[1,1]) * %s[g] }",
                    nrow(K), node("Raw"), node("Unit"), node("C"), node("Raw")))
        } else {
          data[[node("Gdiag")]] <- g_diag
          code <- c(code,
            sprintf("for(g in 1:%d){ %s[g] ~ dnorm(0,1); %s[g] <- sqrt(%s[g] * %s[1,1]) * %s[g] }",
                    nrow(K), node("Raw"), node("Unit"), node("Gdiag"), node("C"), node("Raw")))
        }
      } else {
        code <- c(code,
          sprintf("for(l in 1:%d){ %s[l] ~ dnorm(0,1) }", size, node("Raw")),
          sprintf("for(g in 1:%d){ for(c in 1:%d){ %s[g,c] <- %s[(g-1)*%d+c] }}",
                  nrow(K), p, node("RawMat"), node("Raw"), p),
          sprintf("for(g in 1:%d){ %s[g,1:%d] <- rmproject(%s[,], %s[g,1:%d]) }",
                  nrow(K), node("UnitMat"), p, node("C"), node("RawMat"), p))
        if (unit_diag) {
          code <- c(code,
            sprintf("for(g in 1:%d){ for(c in 1:%d){ %s[(g-1)*%d+c] <- %s[g,c] }}",
                    nrow(K), p, node("Unit"), p, node("UnitMat")))
        } else {
          data[[node("Gdiag")]] <- sqrt(g_diag)
          code <- c(code,
            sprintf("for(g in 1:%d){ for(c in 1:%d){ %s[(g-1)*%d+c] <- %s[g] * %s[g,c] }}",
                    nrow(K), p, node("Unit"), p, node("Gdiag"), node("UnitMat")))
        }
      }
    } else {
      code <- c(code, sprintf("for(g in 1:%d){ for(h in 1:%d){", nrow(K), nrow(K)),
        sprintf("for(c1 in 1:%d){ for(c2 in 1:%d){", p, p),
        sprintf("%s[(g-1)*%d+c1,(h-1)*%d+c2] <- %s[g,h]*%s[c1,c2]",
          node("Cov"), p, p, node("G"), node("C")), "}}}}",
        sprintf("for(l in 1:%d){ %s[l] ~ dnorm(0,1) }", size, node("Raw")),
        sprintf("%s[1:%d] <- rmproject(%s[,],%s[])", node("Unit"), size, node("Cov"), node("Raw")))
    }
    for (h in seq_len(size)) {
      label <- sprintf("mu__xREx__%s", names(mv$blocks)[j])
      append <- function(field, value) {
        id <- sprintf("%s_xRE_%sx[%d,%d]", label, field, (h - 1L) %/% p + 1L, (h - 1L) %% p + 1L)
        binding <- paste0(node(field), h)
        monitor[id] <<- binding
        code <<- c(code, paste(binding, "<-", value))
      }
      if (kind$monitor$latent) {
        if (centered) append("center", sprintf("%s[%d]", node("B"), h))
        else append("Z", sprintf("%s[%d]", node("Raw"), h))
      }
      if (kind$monitor$coefficients) append("coef", sprintf("%s * %s[%d]", kind$root, node("Unit"), h))
    }
    if (!absorbed_parent[j]) {
      if (direct_centered[j]) {
        terms <- sprintf("%s[i,%d] * %s[(%s[i]-1)*%d+%d]", node("Z"), seq_len(p), node("B"),
                         node("Group"), p, seq_len(p))
        eta <- paste0(eta, " + (", paste(terms, collapse = " + "), ")")
      } else {
        terms <- sprintf("%s[i,%d] * %s[(%s[i]-1)*%d+%d]", node("Z"), seq_len(p), node("Unit"),
                         node("Group"), p, seq_len(p))
        eta <- paste0(eta, " + ", kind$spread, "[i] * (", paste(terms, collapse = " + "), ")")
      }
    }
  }
  if (!is.null(a$bias)) {
    data$se <- a$se
    data$eligible <- as.numeric(!a$bias$exempt)
    eta <- paste0(eta, " + ", a$bias$sign, "*eligible[i]*(PET*se[i] + PEESE*se[i]^2)")
  }
  code <- c(code, sprintf("for(i in 1:N){ sampledMean[i] <- %s }", eta))
  diag_V <- all(a$V[row(a$V) != col(a$V)] == 0)
  if (length(marg_blocks)) {
    marg_axes <- vapply(marg_blocks, function(j) which(.block_owner(a) == j), integer(1))
    code <- c(code, sprintf("margWeight[%d] <- (%s)", seq_along(marg_blocks), mv$expr[marg_axes]))
    marg_spread <- vapply(marg_blocks, function(j) block_info[[j]]$kind$spread, character(1))
    marg_diag <- lapply(marg_blocks, function(j) diag(mv$blocks[[j]]))
    if (diag_V) {
      data$sampleY <- a$y
      data$sampleV <- diag(a$V)
      m_terms <- vapply(seq_along(marg_blocks), function(q) {
        d_q <- marg_diag[[q]]
        if (all(abs(d_q - 1) <= 1e-12)) {
          sprintf("pow(%s[i], 2) * margWeight[%d]", marg_spread[q], q)
        } else {
          k_nm <- paste0("margK", q)
          data[[k_nm]] <<- as.numeric(d_q)
          sprintf("pow(%s[i], 2) * margWeight[%d] * %s[i]", marg_spread[q], q, k_nm)
        }
      }, character(1))
      code <- c(code,
        sprintf("for(i in 1:N){ prec[i] <- 1 / (sampleV[i] + %s); sampleY[i] ~ dnorm(sampledMean[i], prec[i]) }",
                paste(m_terms, collapse = " + ")))
      return(list(code = code, data = data, monitor = monitor,
                  working = list(predictor = "sampledMean", prec = "prec[]")))
    } else {
      v_blocks <- .dependency_blocks(abs(a$V))
      w_arg <- if (length(marg_blocks) == 1L) "margWeight[1]" else "margWeight[]"
      for (k in seq_along(v_blocks)) {
        idx <- v_blocks[[k]]
        m <- length(idx)
        data[[paste0("sampleY", k)]] <- as.numeric(a$y[idx])
        if (m == 1L) {
          r0 <- idx[1L]
          m_terms <- vapply(seq_along(marg_blocks), function(q) {
            kv <- marg_diag[[q]][r0]
            if (kv == 0) "" else sprintf("pow(%s[%d], 2) * margWeight[%d] * %.17g", marg_spread[q], r0, q, kv)
          }, character(1))
          m_terms <- m_terms[nzchar(m_terms)]
          var_expr <- paste(c(sprintf("%.17g", a$V[r0, r0]), m_terms), collapse = " + ")
          code <- c(code,
            sprintf("cholBlock%d[1] <- sqrt(%s)", k, var_expr),
            sprintf("sampleY%d[1] ~ dnorm(sampledMean[%d], 1 / pow(cholBlock%d[1], 2))", k, r0, k))
          next
        }
        data[[paste0("known", k)]] <- as.numeric(a$V[idx, idx, drop = FALSE])
        data[[paste0("kernel", k)]] <- as.numeric(unlist(lapply(marg_blocks, function(j) {
          mv$blocks[[j]][idx, idx, drop = FALSE]
        }), use.names = FALSE))
        contig <- identical(as.integer(idx), seq.int(idx[1L], idx[m]))
        if (!contig || !is.null(a$component_scale)) data[[paste0("sampleIdx", k)]] <- as.integer(idx)
        if (is.null(a$component_scale)) {
          if (contig) {
            sd_arg <- sprintf("spread[%d:%d]", idx[1L], idx[m])
          } else {
            code <- c(code, sprintf("for(i in 1:%d){ sdBlock%d[i] <- spread[sampleIdx%d[i]] }", m, k, k))
            sd_arg <- sprintf("sdBlock%d[]", k)
          }
        } else {
          for (q in seq_along(marg_blocks)) {
            off <- as.integer((q - 1L) * m)
            code <- c(code, sprintf("for(i in 1:%d){ sdBlock%d[i + %d] <- %s[sampleIdx%d[i]] }",
                                    m, k, off, marg_spread[q], k))
          }
          sd_arg <- sprintf("sdBlock%d[]", k)
        }
        l_size <- as.integer(m * (m + 1L) / 2L)
        code <- c(code, sprintf("cholBlock%d[1:%d] <- rmblockchol(known%d[], %s, kernel%d[], %s)",
                                k, l_size, k, w_arg, k, sd_arg))
        if (contig) {
          code <- c(code, sprintf("sampleY%d[1:%d] ~ drmmvchol(sampledMean[%d:%d], cholBlock%d[])",
                                  k, m, idx[1L], idx[m], k))
        } else {
          code <- c(code,
            sprintf("for(i in 1:%d){ sampledMeanB%d[i] <- sampledMean[sampleIdx%d[i]] }", m, k, k),
            sprintf("sampleY%d[1:%d] ~ drmmvchol(sampledMeanB%d[], cholBlock%d[])", k, m, k, k))
        }
      }
      return(list(code = code, data = data, monitor = monitor,
                  working = list(blocks = v_blocks, predictor = "sampledMean",
                                 covariance = sprintf("cholBlock%d[]", seq_along(v_blocks)), cholesky = TRUE)))
    }
  }
  if (diag_V) {
    data$sampleY <- a$y
    data$samplePrec <- 1 / diag(a$V)
    code <- c(code, "for(i in 1:N){ sampleY[i] ~ dnorm(sampledMean[i], samplePrec[i]) }")
  } else {
    v_blocks <- .dependency_blocks(abs(a$V))
    if (length(v_blocks) > 1L) {
      singletons <- unlist(v_blocks[lengths(v_blocks) == 1L], use.names = FALSE)
      if (length(singletons)) {
        data$sampleYs <- a$y[singletons]
        data$samplePrecs <- 1 / diag(a$V)[singletons]
        data$sampleIdxS <- as.integer(singletons)
        code <- c(code, sprintf("for(i in 1:%d){ sampleYs[i] ~ dnorm(sampledMean[sampleIdxS[i]], samplePrecs[i]) }",
                                length(singletons)))
      }
      multi <- v_blocks[lengths(v_blocks) > 1L]
      for (k in seq_along(multi)) {
        idx <- multi[[k]]
        m <- length(idx)
        data[[paste0("sampleY", k)]] <- a$y[idx]
        data[[paste0("samplePrec", k)]] <- chol2inv(chol(a$V[idx, idx, drop = FALSE]))
        if (identical(as.integer(idx), seq.int(idx[1L], idx[m]))) {
          code <- c(code, sprintf("sampleY%d[1:%d] ~ dmnorm(sampledMean[%d:%d], samplePrec%d[,])",
                                  k, m, idx[1L], idx[m], k))
        } else {
          data[[paste0("sampleIdx", k)]] <- as.integer(idx)
          code <- c(code,
            sprintf("for(i in 1:%d){ sampledMeanB%d[i] <- sampledMean[sampleIdx%d[i]] }", m, k, k),
            sprintf("sampleY%d[1:%d] ~ dmnorm(sampledMeanB%d[], samplePrec%d[,])", k, m, k, k))
        }
      }
    } else {
      data$sampleY <- a$y
      data$samplePrecision <- chol2inv(chol(a$V))
      code <- c(code, "sampleY[1:N] ~ dmnorm(sampledMean[],samplePrecision[,])")
    }
  }
  list(code = code, data = data, monitor = monitor,
       working = list(blocks = list(seq_along(a$y)), covariance = a$V, predictor = "sampledMean"))
}

# Selection fixes the integration boundary before any choice of sampler.
# Integrated sources have no latent coordinate to translate. For a retained
# membership intercept, translate the sampled Gaussian, then recover the
# standard-normal innovation consumed by every existing likelihood path.
# See `.selection_coordinates()` for admissible retained intercepts.
.selection_backend <- function(a, controls) {
  s <- a$selection
  if (is.null(s)) .invalid("A retained random sampling request needs an explicit selection plan.")
  for (j in seq_along(controls)) {
    control <- controls[[j]]
    key <- s$keys[j]
    control$retained <- j %in% s$retained
    if (!control$retained) {
      if (identical(control$mode, "mean_centered")) {
        .invalid(paste0("Mean-centered parameterization is unavailable for integrated selection source '",
          key, "'. Use 'random_block(parameterization = \"centered\")' or ",
          "'random_block(parameterization = \"noncentered\")' in 'prior_heterogeneity'."))
      }
      if (control$monitor$coefficients) .unsupported("Coefficient monitors for integrated selection sources")
      controls[[j]] <- control
      next
    }
    mode <- control$mode
    if (is.null(mode) || mode == "auto") mode <- "noncentered"
    control$mode <- mode
    if (mode != "noncentered" || control$monitor$coefficients) {
      if (is.null(s$membership[[j]]) || !is.null(.effect_plan(a, j))) {
        .unsupported("Centered sampling or coefficient monitors outside retained selection intercepts")
      }
      root <- if (is.null(a$component_scale)) "tau" else {
        a$component_scale$roots[[a$component_scale$block_root[j]]]$id
      }
      control$root <- root
      control$mean <- "0"
      if (mode == "mean_centered") {
        intercept <- which(a$design$terms == "intercept")
        if (length(intercept) != 1L) .invalid("Mean centering requires one matching location intercept.")
        control$mean <- paste0("coefficient", intercept)
      }
      if (mode != "noncentered") {
        positive <- function(law) is.null(law) || (law$lower >= 0 && law$upper > 0)
        valid <- !is.null(a$priors[[root]]) && positive(a$priors[[root]]) &&
          positive(a$nulls[[root]]) && !key %in% names(a$mv$switches)
        if (length(a$mv$blocks) == 2L && is.null(a$mv$component_plan)) {
          for (law in list(a$priors$rho, a$nulls$rho)) {
            if (!is.null(law)) valid <- valid && if (j == 1L) law$lower < 1 else law$upper > 0
          }
        }
        if (!valid) .invalid(paste("Centered sampling needs a strictly positive SD in every model for", key))
      }
    }
    controls[[j]] <- control
  }
  controls
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Coordinates of retained selection intercepts
#'
#' Builds the chart and monitor bindings for the selection graph.
#'
#' @section Model and estimand of the retained context:
#' For a retained membership source \eqn{j}, the selection likelihood
#' conditions on one innovation \eqn{Z_g\sim N(0,1)} per group. With root
#' SD \eqn{t} and kernel weight \eqn{q}, the monitored intercept deviation is
#' \eqn{sZ_g} where `contextSD` is \eqn{s=t\sqrt q}. At row \eqn{i} the
#' contribution is \eqn{d_i\sqrt q Z_g} for root SD predictor \eqn{d_i}.
#'
#' @section Derivation:
#' 1. `.selection_backend()` chooses a translation \eqn{a} of zero or the
#'    matched location intercept node. A centered chart samples
#'    `contextB` \eqn{B_g=a+sZ_g} with density \eqn{\varphi((B_g-a)/s)/s}.
#' 2. `charts` passes node, mean and SD for the inverse map
#'    \eqn{Z_g=(B_g-a)/s}. The selection law still uses that innovation.
#'    `contextEffect` multiplies it by \eqn{s} for coefficient monitoring.
#'
#' @section What must not change:
#' Only retained sources have coordinates. Require positive SD for an
#' inverse map and keep the original normalization event.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-retained-centering.R`
#' * `tests/testthat/test-gaussian-joint.R`
#'
#' @param a Prepared selection analysis.
#' @return Code, monitor names and centered coordinate maps.
#' @noRd
.selection_coordinates <- function(a) {
  code <- character()
  monitor <- character()
  charts <- list()
  for (j in a$selection$retained) {
    control <- a$random_backend[[j]]
    if (is.null(control$root)) next
    groups <- seq_len(max(a$selection$membership[[j]]))
    axis <- which(a$selection$owner == j)
    sd <- paste0("contextSD", j)
    code <- c(code, sprintf("%s <- %s * sqrt(shape[%d])", sd, control$root, axis))
    for (g in groups) {
      node <- paste0("contextB", j, "g", g)
      id <- sprintf("context%d[%d]", j, g)
      label <- paste0("mu__xREx__", a$selection$keys[j], "_xRE_")
      if (control$mode != "noncentered") {
        charts[[id]] <- list(node = node, mean = control$mean, sd = sd)
        if (control$monitor$latent) monitor[sprintf("%scenterx[%d,1]", label, g)] <- node
      }
      if (control$monitor$coefficients) {
        effect <- paste0("contextEffect", j, "g", g)
        code <- c(code, sprintf("%s <- %s * %s", effect, sd, id))
        monitor[sprintf("%scoefx[%d,1]", label, g)] <- effect
      }
    }
  }
  list(code = code, monitor = monitor, charts = charts)
}
