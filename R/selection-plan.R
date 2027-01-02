# Resolve publication identities independently of the statistical sources.
# A random block is estimate-level iff its grouping key is one-to-one.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Sources and independent blocks of a selection model
#'
#' Resolves which Gaussian variation enters the publication denominator for `.selection_graph()`.
#'
#' @section Model and estimand of the candidate distribution:
#' At fixed model parameters take independent centered Gaussian random
#' sources \eqn{U_j\sim N(0,C_j)} and sampling vector \eqn{e\sim N(0,V)}.
#' Partition sources into retained \eqn{R} and integrated \eqn{I}. Starting
#' from the location \eqn{\eta} including any bias slope, the candidate is
#' \deqn{X\mid U_R,e_R\sim N\left(\eta+\sum_{j\in R}U_j+e_R,\ \sum_{j\in I} C_j+V_I\right).}
#' Here \eqn{(e_R,V_I)=(0,V)} when sampling is integrated and \eqn{(e,0)}
#' when conditioned. The denominator is the conditional expectation of
#' the product of eligible weights or of one best weight per publication.
#' It must be positive almost surely. With sampling retained, the plan
#' rejects fixed zero weights but admits an independent point mass at zero.
#'
#' @section Derivation:
#' 1. Match `levels` to source roles shared by all selection branches.
#'    Unclustered variation is estimate-level. For clustered estimates
#'    the identity and shared membership kernels have variance multipliers
#'    \eqn{1-\rho,\rho}. In multivariate models at most one grouping can
#'    be estimate-level, with a distinct group for each row.
#'    `owner` keeps every basis kernel
#'    of a source under the same role.
#' 2. `ranks` maps common bins to local ranks. Best branches share one
#'    partition from publication IDs, cluster labels or univariate singletons.
#'    Check that the absolute integrated kernels and integrated sampling
#'    covariance have no links across best groups.
#' 3. Independent Gaussian subvectors factor when cross covariance is
#'    zero. Build `partition` from possible integrated links, all of
#'    `known` for the observed density and links within each best group.
#'    Retained random effects are fixed in this factorization. The simple
#'    independent product case can use `.observation_code()` directly.
#' 4. For singular sampling covariance, positive semidefinite summands
#'    have \eqn{\ker(A+B)=\ker A\cap\ker B} by their quadratic forms.
#'    Integrated variation must restore full support. When `structure`
#'    and `components` are absent, screen multirow blocks with fixed
#'    support. Apply fixed log-scale predictors by diagonal congruence,
#'    rescale nonzero kernels by positive constants and test the sum with
#'    `known` for positive definiteness.
#' 5. For retained sources store membership, a group factor, a group and
#'    coefficient factor, or connected row blocks. `psd_chol_lower` factors
#'    a scaled matrix and restores the square root of the scale. These
#'    representations feed the same covariance to `.selection_graph()`.
#'
#' @section What must not change:
#' Conditioning keeps the full source outside normalization. Publication identity is separate from dependence. Only independent product rows with integrated sampling admit non-unit powers.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-selection-grouped.R`
#' * `tests/testthat/test-selection-cache.R`
#' * `tests/testthat/test-model-resolution.R`
#'
#' @param bias Bias plan.
#' @param data Retained data.
#' @param V Known sampling covariance if supplied.
#' @param se Sampling SEs.
#' @param mv Multivariate random structure.
#' @param cluster Specialized cluster labels.
#' @param control Integration controls.
#' @param weights Case powers.
#' @param force Require the general graph for simple selection.
#' @param scale Common scale design.
#' @param component_scale Component scale designs.
#' @param priors Parameter priors.
#' @param nulls Null laws.
#' @return Selection plan or NULL when no general selection graph is needed.
#' @noRd
.selection_plan <- function(bias, data, V, se, mv, cluster, control, weights, force = FALSE,
                            scale = NULL, component_scale = NULL, priors = NULL, nulls = NULL) {
  branches <- bias$branches
  active <- which(bias$kind == "selection")
  if (!length(active)) return(NULL)
  roles <- function(b) c(estimate = b$model$estimate_random_effects,
    other = b$model$other_random_effects, sampling = b$model$known_sampling_variance)
  role <- roles(branches[[active[1L]]])
  if (!all(vapply(branches[active], function(b) identical(roles(b), role), logical(1)))) {
    .invalid("Selection branches must agree on which sources are integrated.")
  }
  n <- length(se)
  best <- vapply(branches, function(b) identical(b$model$weight_rule, "best"), logical(1))
  ranks <- matrix(1, length(branches), length(bias$cuts)-1L)
  publication <- variable <- NULL
  for (j in active) {
    ranks[j, ] <- bias$map[[j]]
    if (best[j]) {
      name <- branches[[j]]$model$group
      x <- if (is.null(name)) cluster else data[[name]]
      if (is.null(x) && is.null(name) && is.null(mv)) x <- seq_len(n)
      if (length(x) != n || anyNA(x) || !is.atomic(x)) {
        .invalid("Best selection needs a complete publication grouping column.")
      }
      group <- match(x, unique(x))
      if (!is.null(publication) && !identical(group, publication)) .invalid("Best branches use different publication groups.")
      publication <- group
      variable <- name
    }
  }
  if (is.null(mv)) {
    keys <- if (is.null(cluster)) "estimate" else c("estimate", "cluster")
    levels <- c("estimate", if (!is.null(cluster)) "other")
    kernels <- list(diag(n))
    if (!is.null(cluster)) kernels[[2L]] <- outer(cluster, cluster, "==") * 1
    expressions <- if (is.null(cluster)) "1" else c("1 - rho", "rho")
    owner <- seq_along(keys)
  } else {
    keys <- names(mv$blocks)
    levels <- ifelse(vapply(mv$terms, anyDuplicated, integer(1)) == 0L, "estimate", "other")
    if (sum(levels == "estimate") > 1L) .invalid("Only one estimate-level random grouping is allowed for selection.")
    kernels <- mv$kernel
    expressions <- mv$expr
    owner <- if (!is.null(mv$owner)) mv$owner else if (!is.null(mv$structure)) rep(1L, length(kernels)) else seq_along(kernels)
  }
  source_roles <- setNames(unname(role[levels]), keys)
  retained <- which(source_roles == "condition")
  integrated <- which(source_roles[owner] == "integrate")
  sampling <- role[["sampling"]] == "condition"
  simple <- !sampling && !any(best) && role[["estimate"]] == "integrate" &&
    (role[["other"]] == "condition" || !"other" %in% levels) && (is.null(V) || !any(V[row(V) != col(V)] != 0)) &&
    is.null(mv$structure) && is.null(mv$component_plan) && length(retained) <= 1L
  if (simple && !is.null(mv)) {
    simple <- all(vapply(seq_along(keys), function(j) {
      ids <- as.integer(mv$terms[[j]])
      all(mv$blocks[[j]] == outer(ids,ids,"=="))
    }, logical(1)))
  }
  overrides <- vapply(mv$controls, function(x) !is.null(x$mode) || x$monitor$coefficients, logical(1))
  if (simple && !force && !any(overrides)) return(NULL)
  if (sampling && any(vapply(branches[active], function(b) {
    isTRUE(b$weights$type == "fixed") && any(b$weights$omega == 0)
  }, logical(1)))) .invalid("Sampling conditioning requires positive publication weights.")
  known <- if (is.null(V)) diag(se^2, n) else V
  dependence <- Reduce("+", lapply(kernels[integrated], abs), init = matrix(0, n, n))
  if (!sampling) dependence <- dependence + abs(known)
  if (any(best) && any(dependence[outer(publication, publication, "!=")] != 0)) {
    .invalid("Integrated covariance connects different publication groups.")
  }
  # The observed Gaussian likelihood includes V even when errors are
  # retained. Best adds connections between independent sampling blocks.
  links <- dependence + abs(known)
  if (any(best)) links <- links + outer(publication, publication, "==")
  partition <- .dependency_blocks(links)
  # Repetitions share these effects, also if a group has a single estimate.
  if (any(weights != 1) && "other" %in% levels[source_roles == "integrate"]) {
    .invalid("Repetitions of a weighted estimate share the integrated random effects. Set other_random_effects = 'condition' in selection_model(), or omit 'weights'.")
  }
  # A power of the likelihood is defined for each estimate only if they are selected independently.
  if (any(weights != 1) && (sampling || any(best) || any(lengths(partition) > 1L))) {
    .invalid(paste("Weights need estimates that are selected independently given the retained random effects.",
                   if (sampling) "Set known_sampling_variance = 'integrate' in selection_model(), or omit 'weights'."
                   else "Omit 'weights'."))
  }
  if (isTRUE(mv$singular)) {
    if (!length(integrated)) {
      .invalid("Selection with singular sampling covariance requires an integrated variance component restoring full support.")
    }
    if (is.null(mv$structure) && is.null(mv$components)) {
      kernel_scale_info <- function(q) {
        if (!is.null(component_scale)) {
          root <- component_scale$roots[[component_scale$kernel_root[q]]]
          if (!length(root$axis_ids)) {
            r_law <- priors[[root$id]]
            if (!is.null(r_law) && identical(r_law$distribution, "point") &&
                identical(as.numeric(r_law$parameters$location), 0) && is.null(nulls[[root$id]])) {
              return(list(zero = TRUE))
            }
          }
          slope_ids <- root$ids
          X_s <- if (length(slope_ids)) unname(root$design$matrix[, slope_ids, drop = FALSE]) else NULL
        } else if (!is.null(scale)) {
          slopes <- which(scale$terms != "intercept")
          slope_ids <- scale$ids[slopes]
          X_s <- if (length(slopes)) unname(scale$matrix[, slopes, drop = FALSE]) else NULL
        } else {
          slope_ids <- character(0)
          X_s <- NULL
        }
        if (!length(slope_ids)) {
          return(list(zero = FALSE, X_s = NULL, fixed = integer(0), fixed_vals = numeric(0), varying = integer(0)))
        }
        is_fixed <- vapply(slope_ids, function(id) {
          law <- priors[[id]]
          !is.null(law) && identical(law$distribution, "point") && is.null(nulls[[id]])
        }, logical(1))
        fixed_idx <- which(is_fixed)
        fixed_vals <- if (length(fixed_idx)) {
          vapply(slope_ids[fixed_idx], function(id) as.numeric(priors[[id]]$parameters$location), numeric(1))
        } else numeric(0)
        list(zero = FALSE, X_s = X_s, fixed = fixed_idx, fixed_vals = fixed_vals, varying = which(!is_fixed))
      }
      scale_infos <- lapply(integrated, kernel_scale_info)
      for (rows in partition) {
        if (length(rows) <= 1L) next
        S_h <- known[rows, rows, drop = FALSE]
        s0 <- max(abs(S_h))
        S_norm <- if (s0 > 0) S_h / s0 else matrix(0, length(rows), length(rows))
        param_dependent <- FALSE
        for (idx_q in seq_along(integrated)) {
          info_q <- scale_infos[[idx_q]]
          if (isTRUE(info_q$zero)) next
          K_h <- kernels[[integrated[idx_q]]][rows, rows, drop = FALSE]
          if (max(abs(K_h)) == 0) next
          if (length(info_q$varying)) {
            pos_r <- which(diag(K_h) > 0)
            if (length(pos_r) > 1L) {
              varies <- any(vapply(info_q$varying, function(col) {
                xv <- info_q$X_s[rows[pos_r], col]
                any(xv != xv[1L])
              }, logical(1)))
              if (varies) {
                param_dependent <- TRUE
                break
              }
            }
          }
          if (length(info_q$fixed)) {
            log_d <- drop(info_q$X_s[rows, info_q$fixed, drop = FALSE] %*% info_q$fixed_vals)
            d_fixed <- exp(log_d - mean(log_d))
            K_h <- K_h * tcrossprod(d_fixed)
          }
          sq <- max(abs(K_h))
          if (sq > 0) S_norm <- S_norm + K_h / sq
        }
        if (param_dependent) next
        ev_h <- eigen(S_norm, symmetric = TRUE, only.values = TRUE)$values
        if (min(ev_h) <= max(ev_h) * length(rows) * .Machine$double.eps * 10) {
          .invalid("Selection with singular sampling covariance requires an integrated variance component restoring full support.")
        }
      }
    }
  }
  # A single membership kernel has one independent standard Normal
  # per group. Restrict its graph dependencies to those groups.
  # For general retained sources, partition by connected components so
  # JAGS builds and factorizes only local covariance blocks.
  membership <- setNames(vector("list", length(keys)), keys)
  coef_factor <- setNames(vector("list", length(keys)), keys)
  group_factor <- setNames(vector("list", length(keys)), keys)
  retained_blocks <- setNames(vector("list", length(keys)), keys)
  psd_chol_lower <- function(M) {
    G <- nrow(M)
    if (!all(is.finite(M))) return(NULL)
    d_raw <- diag(M)
    if (any(d_raw < 0)) return(NULL)
    s_max <- max(abs(M))
    if (s_max == 0) {
      L <- matrix(0, G, G)
      Lt <- t(L)
      return(list(L = unname(L), L_packed = as.numeric(Lt[row(Lt) <= col(Lt)])))
    }
    M_n <- M / s_max
    L_n <- tryCatch(t(chol(M_n)), error = function(e) NULL)
    if (is.null(L_n)) {
      L_n <- matrix(0, G, G)
      for (j in seq_len(G)) {
        d_jj <- M_n[j, j]
        s <- d_jj - if (j > 1L) sum(L_n[j, seq_len(j - 1L)]^2) else 0
        if (d_jj == 0) {
          if (abs(s) > 1e-12) return(NULL)
          next
        }
        tol_j <- 1e-12 * d_jj
        if (s < -tol_j) return(NULL)
        if (s <= tol_j) next
        d <- sqrt(s)
        L_n[j, j] <- d
        if (j < G) {
          rows <- (j + 1L):G
          prev <- if (j > 1L) drop(L_n[rows, seq_len(j - 1L), drop = FALSE] %*% L_n[j, seq_len(j - 1L)]) else 0
          L_n[rows, j] <- (M_n[rows, j] - prev) / d
        }
      }
      R_rec <- tcrossprod(L_n)
      if (!all(is.finite(R_rec)) || max(abs(R_rec - M_n)) > 1e-10) return(NULL)
      d_n <- diag(M_n)
      pos <- d_n > 0
      if (any(pos) && any(abs(diag(R_rec)[pos] - d_n[pos]) > 1e-10 * d_n[pos])) return(NULL)
    }
    L <- sqrt(s_max) * L_n
    Lt <- t(L)
    list(L = unname(L), L_packed = as.numeric(Lt[row(Lt) <= col(Lt)]))
  }
  for (j in retained) {
    which_kernel <- which(owner == j)
    if (length(which_kernel) == 1L) {
      labels <- if (!is.null(mv)) mv$terms[[j]] else if (levels[j] == "estimate") seq_len(n) else cluster
      ids <- match(labels, unique(labels))
      K <- kernels[[which_kernel]]
      if (all(K == outer(ids, ids, "=="))) {
        membership[[j]] <- ids
        next
      }
    }
    plan_j <- if (!is.null(mv)) {
      if (!is.null(mv$components)) mv$components[[j]] else mv$structure
    } else NULL
    if (!is.null(plan_j) && length(which_kernel) == nrow(plan_j$pairs)) {
      ids <- as.integer(mv$terms[[j]])
      G <- max(ids)
      first_occ <- match(seq_len(G), ids)
      K_blk <- mv$blocks[[j]]
      K_g <- K_blk[first_occ, first_occ, drop = FALSE]
      s_r <- max(abs(K_g))
      tol <- if (s_r == 0) 0 else 1e-12 * s_r
      if (max(abs(K_blk - K_g[ids, ids, drop = FALSE])) <= tol &&
          max(abs(K_g - t(K_g))) <= tol) {
        ch <- psd_chol_lower(K_g)
        if (!is.null(ch)) {
          Z <- unname(plan_j$Z)
          rounding <- unname(.design_rounding(Z, attr(plan_j, "rounding")))
          p <- ncol(Z)
          pairs <- plan_j$pairs
          C_basis <- lapply(seq_len(nrow(pairs)), function(q) {
            E <- matrix(0, p, p)
            r <- pairs[q, 1L]
            c_idx <- pairs[q, 2L]
            E[r, c_idx] <- 1
            E[c_idx, r] <- 1
            E
          })
          diag_K <- all(K_g[row(K_g) != col(K_g)] == 0)
          g_diag <- if (diag_K) pmax(0, diag(K_g)) else NULL
          unit_diag <- diag_K && all(abs(g_diag - 1) <= 1e-12)
          if (diag_K) {
            used <- .used_coefficients(Z, rounding, ids, C_basis, expressions[which_kernel])
            Z <- used$Z
            rounding <- used$rounding
            if (ncol(Z) < p) {
              p <- ncol(Z)
              C_basis <- lapply(C_basis, function(E) E[seq_len(p), seq_len(p), drop = FALSE])
            }
          }
          coef_factor[[j]] <- list(
            index = ids, G = G, p = p, Z = Z, design_rounding = rounding, coefficients = ncol(plan_j$Z),
            C_basis = C_basis,
            diag_K = diag_K, unit_diag = unit_diag,
            g_sqrt = if (diag_K && !unit_diag) sqrt(g_diag) else NULL,
            L = ch$L, L_packed = ch$L_packed
          )
          next
        }
      }
    }
    if (length(which_kernel) == 1L) {
      labels <- if (!is.null(mv)) mv$terms[[j]] else if (levels[j] == "estimate") seq_len(n) else cluster
      ids <- match(labels, unique(labels))
      K <- kernels[[which_kernel]]
      G <- max(ids)
      first_occ <- match(seq_len(G), ids)
      R_small <- K[first_occ, first_occ, drop = FALSE]
      s_r <- max(abs(R_small))
      tol <- if (s_r == 0) 0 else 1e-12 * s_r
      if (max(abs(K - R_small[ids, ids, drop = FALSE])) <= tol &&
          max(abs(R_small - t(R_small))) <= tol) {
        ch <- psd_chol_lower(R_small)
        if (!is.null(ch)) {
          group_factor[[j]] <- list(index = ids, G = G, L = ch$L, L_packed = ch$L_packed)
          next
        }
      }
    }
    adj <- Reduce("+", lapply(kernels[which_kernel], abs), init = matrix(0, n, n))
    retained_blocks[[j]] <- lapply(.dependency_blocks(adj), sort)
  }
  list(roles = role, best = best, ranks = ranks, control = control, publication_groups = publication,
       membership = membership, coef_factor = coef_factor, group_factor = group_factor, retained_blocks = retained_blocks,
       publication_variable = variable, partition = partition, source_roles = source_roles,
       keys = keys, owner = owner, integrated = integrated, retained = retained, sampling = sampling,
       kernels = kernels, expressions = expressions, known = known)
}

# Kernels with the same coefficient enter the covariance only through their sum.
# See `.used_coefficients()` for the model and derivation.
.merge_kernels <- function(kernels, expressions) {
  group <- match(expressions, unique(expressions))
  list(first = which(!duplicated(group)),
       kernels = unname(lapply(split(kernels, group), function(K) Reduce("+", K))))
}

# Bounds of the rounding errors of a random-effect design. Fits of earlier development versions have none, or others under another name.
# See `.effect_scores()` for the model and derivation.
.design_rounding <- function(Z, rounding) {
  if (!is.null(rounding)) return(rounding)
  # Only whole numbers have no rounding error.
  if (any(Z != round(Z))) {
    stop(errorCondition("This fit does not have the rounding errors of its random-effect predictors. Fit the model again with this version of RoBMA.",
                        class = "RoBMA_refit_required", call = NULL))
  }
  0 * Z
}

# Independent groups that observe only some of their exchangeable coefficients
# need no innovations for the others. Exchangeable coefficients can be put in
# any order, so each group has the observed ones first.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Reduced design for exchangeable random coefficients
#'
#' Reduces retained innovations in `.selection_plan()` for independent groups.
#'
#' @section Model and estimand of the retained coefficient covariance:
#' For independent groups with Gaussian coefficients of covariance
#' \eqn{k_g C}, preserve each contribution covariance
#' \eqn{k_g Z_g C Z_g^\top} while dropping unused coordinates.
#' The reduction requires exchangeability of \eqn{C} for every draw.
#'
#' @section Derivation:
#' 1. `.merge_kernels()` groups equal expressions in
#'    \eqn{C=\sum_q a_q E_q}, replacing their terms by
#'    \eqn{a_q\sum_{r:a_r=a_q} E_r} once per distinct expression.
#' 2. If each merged matrix has constant diagonal and constant off-diagonal,
#'    \eqn{P C P^\top=C} for any permutation. Reorder columns separately
#'    in each group to put `used` columns first.
#' 3. Zero columns vanish in the quadratic form. Keep the leading principal
#'    block of size at least two and at least the largest number used.
#'
#' @section What must not change:
#' Group-specific permutations require independent groups. Keep the original design when the covariance can distinguish coordinates.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-mv-fastpaths.R`
#'
#' @param Z Coefficient design.
#' @param rounding Bounds of the rounding errors of `Z`.
#' @param group Independent group indices.
#' @param basis Coefficient covariance bases.
#' @param expressions Corresponding scalar expressions.
#' @return A list with the original or reduced `Z` and `rounding`.
#' @noRd
.used_coefficients <- function(Z, rounding, group, basis, expressions) {
  rows <- split(seq_along(group), group)
  used <- lapply(rows, function(i) which(colSums(Z[i, , drop = FALSE] != 0) > 0))
  # Structures with a variance and a correlation need two coefficients.
  size <- max(2L, lengths(used))
  if (size >= ncol(Z)) return(list(Z = Z, rounding = rounding))
  exchangeable <- vapply(.merge_kernels(basis, expressions)$kernels, function(C) {
    all(diag(C) == C[1L, 1L]) && all(C[row(C) != col(C)] == C[1L, 2L])
  }, logical(1))
  if (!all(exchangeable)) return(list(Z = Z, rounding = rounding))
  lapply(list(Z = Z, rounding = rounding), function(x) {
    out <- matrix(0, nrow(Z), size)
    for (g in seq_along(rows)) out[rows[[g]], seq_along(used[[g]])] <- x[rows[[g]], used[[g]]]
    out
  })
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Gaussian auxiliary coordinates
#'
#' Allocates standard normal sources for `.selection_graph()`.
#'
#' @section Model and estimand of the auxiliary law:
#' Use mutually independent innovations \eqn{z_j\sim N(0,I_{d_j})} for
#' retained Gaussian effects. When sampling error is retained also use
#' two independent \eqn{N(0,I_n)} vectors for `Event::sampling_error()`.
#'
#' @section Derivation:
#' 1. For a factor with \eqn{d_j} columns, \eqn{L_jz_j} has covariance
#'    \eqn{L_jL_j^\top}. Allocate one innovation per membership or group,
#'    one per group and retained coefficient for `coef_factor`, or one
#'    per row in the general representation.
#' 2. Append `samplingContext` when required. For each coordinate request
#'    BayesTools `prior()` with normal mean zero and SD one. `fields`
#'    records its position in `laws`.
#'
#' @section What must not change:
#' These coordinates have their own normalized priors. Their number does not determine the selection conditioning target.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-selection-cache.R`
#' * `tests/testthat/test-selection-predictions.R`
#'
#' @param plan Resolved selection plan.
#' @return Named prior laws and coordinate indices.
#' @noRd
.selection_latent <- function(plan) {
  laws <- fields <- list()
  n <- nrow(plan$known)
  add <- function(key, size) {
    fields[[key]] <<- length(laws) + seq_len(size)
    ids <- sprintf("%s[%d]", key, seq_len(size))
    laws <<- c(laws, setNames(rep(list(prior("normal", list(0,1))), size), ids))
  }
  for (j in plan$retained) {
    ids <- plan$membership[[j]]
    cf <- if (!is.null(plan$coef_factor)) plan$coef_factor[[j]] else NULL
    gf <- plan$group_factor[[j]]
    size <- if (!is.null(ids)) max(ids) else if (!is.null(cf)) cf$G * cf$p else if (!is.null(gf)) gf$G else n
    add(paste0("context", j), size)
  }
  if (plan$sampling) add("samplingContext", 2L*n)
  list(laws = laws, indices = fields)
}

.selection_options <- function(a, best, p = a$selection$control) {
  c(a$bias$sign, as.numeric(best), p$points_per_scramble, p$max_points_per_scramble,
    p$scrambles, p$relative_tolerance, p$seed)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Gaussian graph with vector selection
#'
#' Writes the observation graph, using `.selection_plan()` and `.selection_latent()`.
#'
#' @section Model and estimand of the conditional block likelihood:
#' Let \eqn{B_q} be covariance basis matrices with coefficients \eqn{a_q}
#' and diagonal row SD matrices \eqn{D_q} from the owning scales. For
#' independent Gaussian sources, retained effects contribute to the mean
#' \eqn{m} and integrated random effects to \eqn{K}. With sampling
#' covariance \eqn{V} the unselected outcome has law
#' \deqn{Y\mid U_R\sim N(m,S),\qquad S=V+K,\qquad K=\sum_{q\in I}a_qD_q B_qD_q.}
#' For publication weight \eqn{H}, let \eqn{Z(a,C)=E_{X\sim N(a,C)}[H(X)]}.
#' Integrating sampling error gives density \eqn{\varphi_S(y-m)H(y)/Z(m,S)}.
#' Retaining it gives the factor \eqn{\varphi_S(y-m)H(y)/Z(m+e,K)} at the
#' supplied auxiliary normals. The marginal density averages this factor
#' over the unselected law of \eqn{e\mid y} from `Event::evaluate()`.
#'
#' @section Derivation:
#' 1. `shape` stores \eqn{a_q}. For a membership source use
#'    \eqn{D_{ii}\sqrt{a_q}z_{g(i)}}. For dependent groups replace
#'    \eqn{z} by \eqn{L_G z} with \eqn{L_GL_G^\top=G} the group kernel.
#'    For random coefficients use independent standard normal entries
#'    of \eqn{A} and set `contextBG` to \eqn{L_G A L_C^\top}, where
#'    \eqn{L_C L_C^\top=C=\sum_q a_q E_q} in the coefficient basis.
#'    Taking row design products gives covariance before SD scaling
#'    \deqn{\operatorname{Cov}(U_i,U_k)=G_{g(i),g(k)} Z_i C Z_k^\top.}
#' 2. For other retained blocks map standard normals through the square root
#'    of the weighted kernel sum (scalar for one row, otherwise `rmchol`
#'    and `rmapply`).
#'    Multiply by the owning spread and add each retained effect to `eta`.
#'    Add the gated PET or PEESE shift of `.observation_code()` to form
#'    `selectedMean`. These are forward draws with standard normal priors.
#' 3. `inside` holds the integrated coefficients. `rmblockcov` or explicit
#'    `inner` and `M` entries implement
#'    \deqn{S_{ik}=V_{ik}+\sum_{q\in I}D_{q,ii}D_{q,kk}a_q B_{q,ik}.}
#'    For independent product rows with sampling integrated, `prec` is
#'    \eqn{1/S_{ii}}. Dividing a small kernel by a positive scale and
#'    multiplying its SD by the square root preserves that product.
#'    Use `drmunisel` with signed data, location and row powers, or `dnorm`
#'    for unit powers when all rows are exempt or there is only one bin.
#' 4. For vectors `drmselected` uses \eqn{S} in both density and normalizer
#'    (`V` directly if no random effects are integrated). With sampling
#'    retained, `drmconditioned` also receives `V`, `inner` and the
#'    two innovation vectors for a denominator with mean \eqn{m+e} and
#'    covariance \eqn{K}. Pass branch weights and ranks, zero regions for
#'    exemptions and publication labels when best spans multiple groups.
#'
#' @section What must not change:
#' Keep all rows in the base density. Apply each SD to both covariance axes. Separate observed covariance from candidate covariance even for diagonal sampling errors.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-selection-grouped.R`
#' * `tests/testthat/test-selection-cache.R`
#' * `tests/testthat/test-mv-fastpaths.R`
#' * `tests/testthat/test-maths-selection-graph.R`
#'
#' @param a Prepared analysis with selection, scale and latent plans.
#' @return JAGS data, code and working parameters for the sampler.
#' @noRd
.selection_graph <- function(a) {
  s <- a$selection
  n <- length(a$y)
  region <- a$bias$region
  region[a$bias$exempt] <- 0L
  unisel_ok <- !s$sampling && !any(s$best) && all(lengths(s$partition) == 1L)
  const_spread <- is.null(a$scale) && is.null(a$component_scale)
  args <- list(selectSE = a$se, selectEligible = as.numeric(!a$bias$exempt))
  if (!unisel_ok) {
    args$selectionRanks <- s$ranks
    args$threshold <- a$bias$z[-c(1L, length(a$bias$z))]
    args$thresholdReflected <- as.numeric(a$bias$reflected_flags)
    args$selOptions <- t(vapply(s$best, function(b) .selection_options(a, b), numeric(7)))
  }
  code <- character()
  if (length(s$expressions)) code <- sprintf("shape[%d] <- %s", seq_along(s$expressions), s$expressions)
  # The retained effects of an estimate by source
  addition <- character(length(s$keys))
  cluster <- NULL
  for (j in s$retained) {
    indices <- which(s$owner == j)
    node <- if (is.null(a$component_scale)) "spread" else a$component_scale$roots[[a$component_scale$block_root[j]]]$node
    if (!is.null(s$membership[[j]])) {
      args[[paste0("group", j)]] <- s$membership[[j]]
      if (const_spread) {
        sc_node <- sprintf("retScale%d", j)
        code <- c(code, sprintf("%s <- tau * sqrt(shape[%d])", sc_node, indices))
        loading <- sc_node
      } else {
        loading <- paste0(node, "[i]*sqrt(shape[", indices, "])")
      }
      mem <- s$membership[[j]]
      expr_j <- s$expressions[indices]
      ssm <- if (!const_spread) -1L else if (identical(expr_j, "rho")) 1L else if (identical(expr_j, "1 - rho")) 2L else if (identical(expr_j, "1")) 0L else -1L
      blocks_within_cluster <- all(vapply(s$partition, function(r) length(unique(mem[r])) == 1L, logical(1)))
      if (length(s$retained) == 1L && is.null(a$random_backend) && !s$sampling &&
          blocks_within_cluster && (a$averaged || const_spread)) {
        ids <- a$latent$indices[[paste0("context", j)]]
        if (const_spread) {
          addition[j] <- paste0(" + ", loading, "*context", j, "[group", j, "[i]]")
          cluster <- list(predictor = "selectedMean", loading = loading,
                          membership = mem, innovations = paste0("auxiliary", ids),
                          scale_share_mode = ssm)
        } else {
          code <- c(code, sprintf("for(i in 1:N){ selClusterLoading[i] <- %s }", loading))
          addition[j] <- paste0(" + selClusterLoading[i]*context", j, "[group", j, "[i]]")
          cluster <- list(predictor = "selectedMean", loading = "selClusterLoading[]",
                          membership = mem, innovations = paste0("auxiliary", ids),
                          scale_share_mode = ssm)
        }
      } else {
        addition[j] <- paste0(" + ", loading, "*context", j, "[group", j, "[i]]")
      }
      next
    }
    cf <- if (!is.null(s$coef_factor)) s$coef_factor[[j]] else NULL
    if (!is.null(cf)) {
      args[[paste0("group", j)]] <- cf$index
      args[[paste0("contextZ", j)]] <- cf$Z
      merged <- .merge_kernels(cf$C_basis, s$expressions[indices])
      indices <- indices[merged$first]
      if (length(indices) == 1L) {
        w_node <- sprintf("shape[%d]", indices)
      } else if (identical(indices, seq.int(min(indices), max(indices)))) {
        w_node <- sprintf("shape[%d:%d]", min(indices), max(indices))
      } else {
        for (q in seq_along(indices)) {
          code <- c(code, sprintf("contextW%d[%d] <- shape[%d]", j, q, indices[q]))
        }
        w_node <- sprintf("contextW%d[]", j)
      }
      if (cf$p == 1L) {
        code <- c(code, sprintf("contextLC%d <- sqrt(max(0, %s))", j, w_node))
        if (cf$diag_K) {
          if (cf$unit_diag) {
            code <- c(code, sprintf("for(g in 1:%d){ contextBG%d[g] <- contextLC%d * context%d[g] }",
                                    cf$G, j, j, j))
          } else {
            args[[paste0("contextGsqrt", j)]] <- cf$g_sqrt
            code <- c(code, sprintf("for(g in 1:%d){ contextBG%d[g] <- contextGsqrt%d[g] * contextLC%d * context%d[g] }",
                                    cf$G, j, j, j, j))
          }
        } else {
          args[[paste0("contextLG", j)]] <- cf$L_packed
          code <- c(code,
            sprintf("contextGtmp%d[1:%d] <- rmapply(contextLG%d[], context%d[1:%d])", j, cf$G, j, j, cf$G),
            sprintf("for(g in 1:%d){ contextBG%d[g] <- contextLC%d * contextGtmp%d[g] }", cf$G, j, j, j))
        }
        code <- c(code, sprintf("for(i in 1:N){ contextU%d[i] <- contextZ%d[i,1] * contextBG%d[group%d[i]] }",
                                j, j, j, j))
      } else {
        args[[paste0("contextCK", j)]] <- as.numeric(unlist(merged$kernels, use.names = FALSE))
        l_size <- as.integer(cf$p * (cf$p + 1L) / 2L)
        code <- c(code,
          sprintf("contextLC%d[1:%d] <- rmchol(%s, contextCK%d[])", j, l_size, w_node, j),
          sprintf("for(g in 1:%d){ for(c in 1:%d){ contextRaw%d[g,c] <- context%d[(g-1)*%d+c] }}",
                  cf$G, cf$p, j, j, cf$p))
        if (cf$diag_K) {
          if (cf$unit_diag) {
            code <- c(code, sprintf("for(g in 1:%d){ contextBG%d[g,1:%d] <- rmapply(contextLC%d[], contextRaw%d[g,1:%d]) }",
                                    cf$G, j, cf$p, j, j, cf$p))
          } else {
            args[[paste0("contextGsqrt", j)]] <- cf$g_sqrt
            code <- c(code,
              sprintf("for(g in 1:%d){ contextBtmp%d[g,1:%d] <- rmapply(contextLC%d[], contextRaw%d[g,1:%d]); for(c in 1:%d){ contextBG%d[g,c] <- contextGsqrt%d[g] * contextBtmp%d[g,c] }}",
                      cf$G, j, cf$p, j, j, cf$p, cf$p, j, j, j))
          }
        } else {
          args[[paste0("contextLG", j)]] <- cf$L_packed
          code <- c(code,
            sprintf("for(c in 1:%d){ contextGtmp%d[1:%d,c] <- rmapply(contextLG%d[], contextRaw%d[1:%d,c]) }",
                    cf$p, j, cf$G, j, j, cf$G),
            sprintf("for(g in 1:%d){ contextBG%d[g,1:%d] <- rmapply(contextLC%d[], contextGtmp%d[g,1:%d]) }",
                    cf$G, j, cf$p, j, j, cf$p))
        }
        code <- c(code, sprintf("for(i in 1:N){ contextU%d[i] <- inprod(contextZ%d[i,1:%d], contextBG%d[group%d[i],1:%d]) }",
                                j, j, cf$p, j, j, cf$p))
      }
      scale_term <- if (const_spread) "tau" else paste0(node, "[i]")
      addition[j] <- paste0(" + ", scale_term, "*contextU", j, "[i]")
      next
    }
    gf <- if (!is.null(s$group_factor)) s$group_factor[[j]] else NULL
    if (!is.null(gf)) {
      args[[paste0("group", j)]] <- gf$index
      args[[paste0("contextL", j)]] <- gf$L_packed
      code <- c(code, sprintf("contextG%d[1:%d] <- rmapply(contextL%d[], context%d[1:%d])",
                              j, gf$G, j, j, gf$G))
      if (const_spread) {
        sc_node <- sprintf("retScale%d", j)
        code <- c(code, sprintf("%s <- tau * sqrt(shape[%d])", sc_node, indices))
        loading <- sc_node
      } else {
        loading <- paste0(node, "[i]*sqrt(shape[", indices, "])")
      }
      addition[j] <- paste0(" + ", loading, "*contextG", j, "[group", j, "[i]]")
      next
    }
    blocks <- if (!is.null(s$retained_blocks) && !is.null(s$retained_blocks[[j]])) {
      s$retained_blocks[[j]]
    } else {
      lapply(.dependency_blocks(Reduce("+", lapply(s$kernels[indices], abs), init = matrix(0, n, n))), sort)
    }
    merged <- .merge_kernels(s$kernels[indices], s$expressions[indices])
    indices <- indices[merged$first]
    if (length(indices) == 1L) {
      w_node <- sprintf("shape[%d]", indices)
    } else if (identical(indices, seq.int(min(indices), max(indices)))) {
      w_node <- sprintf("shape[%d:%d]", min(indices), max(indices))
    } else {
      for (p in seq_along(indices)) {
        code <- c(code, sprintf("contextW%d[%d] <- shape[%d]", j, p, indices[p]))
      }
      w_node <- sprintf("contextW%d[]", j)
    }
    for (b in seq_along(blocks)) {
      rows_b <- blocks[[b]]
      m_b <- length(rows_b)
      if (m_b == 1L) {
        k_vals <- vapply(merged$kernels, function(K) K[rows_b, rows_b], numeric(1))
        if (length(indices) == 1L) {
          code <- c(code, sprintf("contextU%d[%d] <- sqrt(max(0, %s * %.17g)) * context%d[%d]",
                                  j, rows_b, w_node, k_vals, j, rows_b))
        } else {
          k_key <- sprintf("contextK%db%d", j, b)
          args[[k_key]] <- k_vals
          code <- c(code, sprintf("contextU%d[%d] <- sqrt(max(0, inprod(%s, %s[]))) * context%d[%d]",
                                  j, rows_b, w_node, k_key, j, rows_b))
        }
        next
      }
      k_key <- sprintf("contextK%db%d", j, b)
      args[[k_key]] <- as.numeric(unlist(lapply(merged$kernels, function(K) K[rows_b, rows_b, drop = FALSE]),
                                         use.names = FALSE))
      l_size <- as.integer(m_b * (m_b + 1L) / 2L)
      l_node <- sprintf("contextL%db%d", j, b)
      code <- c(code, sprintf("%s[1:%d] <- rmchol(%s, %s[])", l_node, l_size, w_node, k_key))
      if (identical(rows_b, seq.int(rows_b[1L], rows_b[m_b]))) {
        rng <- sprintf("%d:%d", rows_b[1L], rows_b[m_b])
        code <- c(code, sprintf("contextU%d[%s] <- rmapply(%s[], context%d[%s])", j, rng, l_node, j, rng))
      } else {
        r_key <- sprintf("contextRows%db%d", j, b)
        args[[r_key]] <- as.integer(rows_b)
        code <- c(code,
          sprintf("for(p in 1:%d){ contextZ%db%d[p] <- context%d[%s[p]] }", m_b, j, b, j, r_key),
          sprintf("contextUb%db%d[1:%d] <- rmapply(%s[], contextZ%db%d[])", j, b, m_b, l_node, j, b),
          sprintf("for(p in 1:%d){ contextU%d[%s[p]] <- contextUb%db%d[p] }", m_b, j, r_key, j, b))
      }
    }
    addition[j] <- paste0(" + ", node, "[i]*contextU", j, "[i]")
  }
  code <- c(code, sprintf("for(i in 1:N){ selectedMean[i] <- eta[i]%s + %d*selectEligible[i]*(PET*selectSE[i] + PEESE*selectSE[i]^2) }",
                          paste(addition, collapse = ""), a$bias$sign))
  if (unisel_ok) {
    v_diag <- diag(s$known)
    if (!length(s$integrated)) {
      args$prec <- as.numeric(1 / v_diag)
    } else {
      code <- c(code, sprintf("inside[%d] <- shape[%d]", seq_along(s$integrated), s$integrated))
      args$selV <- as.numeric(v_diag)
      diags <- lapply(s$kernels[s$integrated], diag)
      const_diag <- all(vapply(diags, function(d) all(d == d[1L]), logical(1)))
      if (const_spread && const_diag) {
        terms <- vapply(seq_along(s$integrated), function(q) {
          c0 <- diags[[q]][1L]
          if (c0 == 0) "" else if (c0 == 1) sprintf("inside[%d]", q) else sprintf("%.17g*inside[%d]", c0, q)
        }, "")
        terms <- terms[nzchar(terms)]
        if (length(terms)) {
          code <- c(code,
            sprintf("selInnerVar <- pow(tau, 2) * (%s)", paste(terms, collapse = " + ")),
            "for(i in 1:N){ prec[i] <- 1 / (selV[i] + selInnerVar) }")
        } else {
          args$selV <- NULL
          args$prec <- as.numeric(1 / v_diag)
        }
      } else if (is.null(a$component_scale)) {
        sc_d <- vapply(diags, function(d) max(abs(d)), numeric(1))
        if (any(sc_d > 0 & sc_d < 1e-8)) {
          norm_d <- Map(function(d, sc) if (sc > 0) d / sc else d, diags, sc_d)
          args$selDiag <- matrix(unlist(norm_d), nrow = n, ncol = length(s$integrated))
          terms <- vapply(seq_along(s$integrated), function(q) {
            if (sc_d[q] == 0) "" else if (sc_d[q] == 1) sprintf("pow(spread[i], 2) * inside[%d] * selDiag[i,%d]", q, q)
            else sprintf("pow(spread[i] * %.17g, 2) * inside[%d] * selDiag[i,%d]", sqrt(sc_d[q]), q, q)
          }, "")
          terms <- terms[nzchar(terms)]
          code <- c(code, sprintf("for(i in 1:N){ prec[i] <- 1 / (selV[i] + %s) }",
                                  if (length(terms)) paste(terms, collapse = " + ") else "0"))
        } else {
          args$selDiag <- matrix(unlist(diags), nrow = n, ncol = length(s$integrated))
          code <- c(code, "for(i in 1:N){ prec[i] <- 1 / (selV[i] + pow(spread[i], 2) * inprod(inside[], selDiag[i,])) }")
        }
      } else {
        nodes <- vapply(a$component_scale$roots, function(root) root$node, "")
        k_nodes <- nodes[a$component_scale$kernel_root[s$integrated]]
        sc_d <- vapply(diags, function(d) max(abs(d)), numeric(1))
        norm_d <- Map(function(d, sc) if (sc > 0 && sc < 1e-8) d / sc else d, diags, sc_d)
        args$selDiag <- matrix(unlist(norm_d), nrow = n, ncol = length(s$integrated))
        terms <- vapply(seq_along(k_nodes), function(q) {
          if (sc_d[q] > 0 && sc_d[q] < 1e-8) {
            sprintf("pow(%s[i] * %.17g, 2) * inside[%d] * selDiag[i,%d]", k_nodes[q], sqrt(sc_d[q]), q, q)
          } else {
            sprintf("pow(%s[i], 2) * inside[%d] * selDiag[i,%d]", k_nodes[q], q, q)
          }
        }, "")
        code <- c(code, sprintf("for(i in 1:N){ prec[i] <- 1 / (selV[i] + %s) }", paste(terms, collapse = " + ")))
      }
    }
    bins <- length(a$bias$cuts) - 1L
    loc_name <- "selectedMean"
    if (a$bias$sign < 0) {
      code <- c(code, "for(i in 1:N){ selLoc[i] <- -selectedMean[i] }")
      loc_name <- "selLoc"
    }
    y_signed <- as.numeric(a$bias$sign * a$y)
    power <- .selection_power(a)
    repeated <- .selection_repeated(a)
    if (length(repeated)) {
      # Each additional repetition of a weighted estimate has its own estimate-level effect.
      args$cutoff <- as.numeric(a$bias$z[2:bins])
      args$repeatY <- array(y_signed[repeated])
      args$repeatRegion <- array(as.numeric(region[repeated]))
      args$repeats <- array(a$weights[repeated] - 1)
      at <- function(x) vapply(repeated, function(i) gsub("[i]", sprintf("[%d]", i), x, fixed = TRUE), "")
      own <- match("estimate", s$keys)
      others <- paste(addition[-own], collapse = "")
      code <- c(code,
        sprintf("repeatMean[%d] <- %d * (%s)", seq_along(repeated), a$bias$sign,
                at(sprintf("eta[i]%s + %d*selectEligible[i]*(PET*selectSE[i] + PEESE*selectSE[i]^2)", others, a$bias$sign))),
        sprintf("repeatY[%1$d] ~ drmselrepeat(repeatMean[%1$d], %2$s, cutoff[], w[branch,], repeatRegion[%1$d], repeats[%1$d])", seq_along(repeated),
                at(paste0(if (const_spread) "tau" else "spread[i]", "*sqrt(shape[", which(s$owner == own), "]), prec[i], selectSE[i]"))))
      # The factor depends on tau also at a constant effect.
      if (!is.null(cluster)) cluster$scale_share_mode <- -1L
    }
    if ((bins == 1L || all(a$bias$exempt)) && all(power == 1)) {
      args$obsUni <- y_signed
      code <- c(code, sprintf("for(i in 1:N){ obsUni[i] ~ dnorm(%s[i], prec[i]) }", loc_name))
    } else {
      args$cutoff <- as.numeric(a$bias$z[2:bins])
      args$selPower <- power
      reg_num <- as.numeric(region)
      elig_num <- as.numeric(!a$bias$exempt)
      # Partition drmunisel by the finest independent retained cluster for O(cluster_size) DAG updates.
      mem_nonnull <- Filter(Negate(is.null), s$membership)
      if (!length(mem_nonnull) && !is.null(s$coef_factor)) {
        cf_diag <- Filter(function(x) !is.null(x) && isTRUE(x$diag_K), s$coef_factor)
        if (length(cf_diag)) mem_nonnull <- lapply(cf_diag, `[[`, "index")
      }
      if (!length(mem_nonnull)) {
        args$obsUni <- y_signed
        args$selReg <- reg_num
        code <- c(code, sprintf(
          "obsUni[1:N] ~ drmunisel(%s[], prec[], selectSE[], cutoff[], w[branch,], selReg[], selectEligible[], selPower[])",
          loc_name))
      } else {
        best_mem <- mem_nonnull[[which.max(vapply(mem_nonnull, max, integer(1)))]]
        groups <- split(seq_len(n), best_mem)
        all_contig <- all(vapply(groups, function(r) identical(r, seq.int(r[1L], r[length(r)])), logical(1)))
        if (all_contig) {
          args$obsUni <- y_signed
          args$selReg <- reg_num
          for (r in groups) {
            rng <- sprintf("%d:%d", r[1L], r[length(r)])
            code <- c(code, sprintf(
              "obsUni[%s] ~ drmunisel(%s[%s], prec[%s], selectSE[%s], cutoff[], w[branch,], selReg[%s], selectEligible[%s], selPower[%s])",
              rng, loc_name, rng, rng, rng, rng, rng, rng))
          }
        } else {
          args$selPower <- NULL
          for (g in seq_along(groups)) {
            r <- groups[[g]]
            m <- length(r)
            args[[sprintf("obsC%d", g)]] <- y_signed[r]
            args[[sprintf("seC%d", g)]] <- as.numeric(a$se[r])
            args[[sprintf("regC%d", g)]] <- reg_num[r]
            args[[sprintf("eligC%d", g)]] <- elig_num[r]
            args[[sprintf("powC%d", g)]] <- power[r]
            args[[sprintf("rowsC%d", g)]] <- as.integer(r)
            code <- c(code,
              sprintf("for(p in 1:%d){ locC%d[p] <- %s[rowsC%d[p]]; precC%d[p] <- prec[rowsC%d[p]] }", m, g, loc_name, g, g, g),
              sprintf("obsC%d[1:%d] ~ drmunisel(locC%d[], precC%d[], seC%d[], cutoff[], w[branch,], regC%d[], eligC%d[], powC%d[])",
                      g, m, g, g, g, g, g, g))
          }
        }
      }
    }
    if (!is.null(cluster)) {
      cluster$prec <- "prec[]"
      working <- cluster
    } else {
      working <- list(predictor = "selectedMean", prec = "prec[]")
    }
    return(list(data = args, code = code, working = working))
  }
  if (length(s$integrated)) code <- c(code, sprintf("inside[%d] <- shape[%d]", seq_along(s$integrated), s$integrated))
  cov_refs <- character(length(s$partition))
  for (h in seq_along(s$partition)) {
    rows <- s$partition[[h]]
    size <- length(rows)
    key <- function(prefix) paste0(prefix, h)
    args[[key("obs")]] <- a$y[rows]
    args[[key("bin")]] <- region[rows]
    contig <- identical(rows, seq.int(rows[1L], rows[size]))
    if (contig) {
      rng <- sprintf("%d:%d", rows[1L], rows[size])
      mean_arg <- sprintf("selectedMean[%s]", rng)
      se_arg <- sprintf("selectSE[%s]", rng)
    } else {
      args[[key("whichRow")]] <- as.integer(rows)
      code <- c(code, sprintf("for(i in 1:%d){ mean%d[i] <- selectedMean[whichRow%d[i]]; se%d[i] <- selectSE[whichRow%d[i]] }",
                              size, h, h, h, h))
      mean_arg <- sprintf("mean%d[]", h)
      se_arg <- sprintf("se%d[]", h)
    }
    if (!s$sampling && !length(s$integrated)) {
      args[[key("V")]] <- s$known[rows, rows, drop = FALSE]
      cov_arg <- sprintf("V%d[,]", h)
      cov_refs[h] <- cov_arg
    } else if (!s$sampling && size > 1L) {
      args[[key("Vflat")]] <- as.numeric(s$known[rows, rows, drop = FALSE])
      args[[key("baseFlat")]] <- as.numeric(unlist(lapply(s$kernels[s$integrated],
        function(K) K[rows, rows, drop = FALSE]), use.names = FALSE))
      w_arg <- if (length(s$integrated) == 1L) "inside[1]" else "inside[]"
      if (const_spread) {
        sd_arg <- "tau"
      } else if (is.null(a$component_scale)) {
        if (contig) {
          sd_arg <- sprintf("spread[%d:%d]", rows[1L], rows[size])
        } else {
          code <- c(code, sprintf("for(i in 1:%d){ sdSel%d[i] <- spread[whichRow%d[i]] }", size, h, h))
          sd_arg <- sprintf("sdSel%d[]", h)
        }
      } else {
        if (is.null(args[[key("whichRow")]])) args[[key("whichRow")]] <- as.integer(rows)
        nodes <- vapply(a$component_scale$roots, function(root) root$node, "")
        k_nodes <- nodes[a$component_scale$kernel_root[s$integrated]]
        for (q in seq_along(k_nodes)) {
          off <- as.integer((q - 1L) * size)
          code <- c(code, sprintf("for(i in 1:%d){ sdSel%d[i + %d] <- %s[whichRow%d[i]] }",
                                  size, h, off, k_nodes[q], h))
        }
        sd_arg <- sprintf("sdSel%d[]", h)
      }
      code <- c(code, sprintf("M%d[1:%d] <- rmblockcov(Vflat%d[], %s, baseFlat%d[], %s)",
                              h, as.integer(size * size), h, w_arg, h, sd_arg))
      cov_arg <- sprintf("M%d[]", h)
      cov_refs[h] <- cov_arg
    } else {
      args[[key("V")]] <- s$known[rows, rows, drop = FALSE]
      if (is.null(args[[key("whichRow")]])) args[[key("whichRow")]] <- as.integer(rows)
      element <- "0"
      if (length(s$integrated)) {
        args[[key("base")]] <- array(unlist(lapply(s$kernels[s$integrated],
          function(K) K[rows, rows, drop = FALSE])), c(size, size, length(s$integrated)))
        if (is.null(a$component_scale)) {
          element <- sprintf("spread[whichRow%d[i]]*spread[whichRow%d[k]]*inprod(inside[],base%d[i,k,])", h, h, h)
        } else {
          nodes <- vapply(a$component_scale$roots, function(root) root$node, "")
          node <- nodes[a$component_scale$kernel_root[s$integrated]]
          element <- paste(sprintf("%s[whichRow%d[i]]*%s[whichRow%d[k]]*inside[%d]*base%d[i,k,%d]",
            node, h, node, h, seq_along(node), h, seq_along(node)), collapse = " + ")
        }
      }
      code <- c(code, sprintf("for(i in 1:%d){for(k in 1:%d){", size, size),
        sprintf("inner%d[i,k] <- %s", h, element),
        sprintf("M%d[i,k] <- V%d[i,k] + inner%d[i,k]", h, h, h), "}}")
      cov_arg <- sprintf("M%d[,]", h)
      cov_refs[h] <- cov_arg
    }
    control <- "selOptions"
    if (any(s$best) && length(unique(s$publication_groups[rows])) > 1L) {
      control <- key("publicationControl")
      settings <- args$selOptions
      settings[s$best, 2L] <- 2
      args[[control]] <- cbind(settings, matrix(s$publication_groups[rows], nrow(settings), length(rows), byrow = TRUE))
    }
    extra <- ""
    if (s$sampling) {
      code <- c(code, sprintf("for(i in 1:%d){", size),
        sprintf("innovation%d[i] <- samplingContext[whichRow%d[i]]", h, h),
        sprintf("innovation%d[i+%d] <- samplingContext[N+whichRow%d[i]]", h, size, h), "}")
      extra <- sprintf(", V%d[,],inner%d[,],innovation%d[]", h, h, h)
    }
    code <- c(code, sprintf(paste0("obs%d[1:%d] ~ %s(%s,%s,%s,threshold[],w[branch,],",
      "selectionRanks[branch,],bin%d[],%s[branch,],thresholdReflected[]%s)"), h, size,
      if (s$sampling) "drmconditioned" else "drmselected", mean_arg, cov_arg, se_arg, h, control, extra))
  }
  if (!any(grepl("selOptions", code, fixed = TRUE))) args$selOptions <- NULL
  # A non-best branch shares the data matrix but ignores group IDs.
  for (name in grep("^publicationControl", names(args), value = TRUE)) {
    args[[name]][!s$best, 2L] <- 3
  }
  working <- if (!s$sampling) {
    list(blocks = s$partition, predictor = "selectedMean", covariance = cov_refs)
  }
  if (!is.null(cluster)) {
    if (all(lengths(s$partition) == 1L)) {
      pb <- character(n)
      pb[unlist(s$partition)] <- sub("\\[,\\]$", "[1,1]", cov_refs)
      cluster$prec_blocks <- pb
    } else {
      cluster$blocks <- s$partition
      cluster$covariance <- cov_refs
    }
    working <- cluster
  }
  list(data = args, code = code, working = working)
}
