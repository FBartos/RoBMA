# All inputs are on the physical scale. Retained sources shift the
# conditional mean. Only integrated variation enters the normalizer.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Gaussian sources inside and outside publication selection
#'
#' Builds the candidate distribution for scoring, prediction and projection.
#'
#' @section Model and estimand of the selection frame:
#' At a parameter draw let \eqn{Y=m+\sum_j u_j+e} with independent
#' \eqn{u_j\sim N(0,C_j)}, \eqn{e\sim N(0,V)} and regression mean \eqn{m}
#' including any active bias shift. For the declared retained sources
#' \eqn{R}, the candidate law before publication is
#' \deqn{Y\mid u_R\sim N(m+\sum_{j\in R}u_j,\sum_{j\notin R}C_j).}
#' Here the sum includes the sampling source with covariance \eqn{V}
#' according to its own role. Return this law and its source components.
#'
#' @section Derivation:
#' 1. `.covariance_slice()` expands a block as `fixed` plus contributions
#'    from its kernels. For owner \eqn{j}, scales \eqn{d_j} and weights
#'    \eqn{w_l}, each entry is
#'    \deqn{(C_j)_{ab}=d_{ja}d_{jb}\sum_{l:\mathrm{owner}(l)=j}w_l(K_l)_{ab}.}
#'    Use the common `tau` or that owner's scales. In the cluster model the
#'    identity and same-cluster kernels have weights \eqn{1-\rho,\rho}.
#' 2. Retained blocks use fitted innovations or fresh standard normals.
#'    A membership index repeats the group innovation. A group factor
#'    first correlates those innovations. For coefficient blocks correlate
#'    groups by `cf$L`, apply the coefficient covariance root within group,
#'    and map coefficients through `cf$Z` and row scales. A diagonal group
#'    kernel supplies its own SD. `reconstruct_retained_block_batch()`
#'    applies the triangular root for general blocks or coefficient vectors.
#' 3. Add retained effects to `location` for `latent_location`, then apply
#'    `.bias_shift()` for `mean`. Sum integrated random covariances into `G`.
#'    With integrated sampling use `total` \eqn{=G+V}. With retained sampling
#'    use `G` and add the error from `reconstruct_sampling_block_batch()`
#'    to `mean`. `skip_reconstruction` leaves that addition to the caller.
#'
#' @section What must not change:
#' Keep fitted innovations aligned with their original coordinates.
#' The complete \eqn{V} belongs to one role. Its factorization does not
#' change which variables the publication law conditions on.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-selection-predictions.R` and `tests/testthat/test-maths-reconstruction.R`.
#'
#' @param a,draws Prepared analysis and parameter draws.
#' @param location,tau Regression locations before bias and random source scales.
#' @param observed Use fitted innovations and observed outcomes.
#' @param skip_reconstruction Defer the sampling shift.
#' @return Candidate locations, compact covariances, retained realizations and their innovations.
#' @noRd
.selection_frame <- function(a, draws, location, tau, observed = TRUE, skip_reconstruction = FALSE) {
  s <- a$selection
  n <- nrow(draws)
  k <- ncol(location)
  scales <- if (is.list(tau)) tau else if (!is.null(a$component_scale)) .component_scales(a, draws)
  if (is.list(tau)) tau <- tau[[1L]]
  if (nrow(location) != n || !identical(dim(location), dim(tau))) .invalid("Unaligned selection sources.")
  V <- .sampling_cov(a)
  zero <- matrix(0, k, k)
  if (is.null(a$mv)) {
    kernels <- list(diag(k))
    weights <- matrix(1, n, 1)
    if (!is.null(a$cluster)) {
      kernels[[2L]] <- if (is.null(a$cluster_kernel)) outer(a$cluster, a$cluster, "==") * 1 else a$cluster_kernel
      weights <- cbind(1 - draws[, "rho"], draws[, "rho"])
    }
  } else {
    kernels <- a$mv$kernel
    weights <- .mv_weights(a, draws)
  }
  noise <- function(name, size) {
    if (!observed) return(matrix(stats::rnorm(n * size), n, size))
    ids <- .auxiliary_names(a, name)
    if (length(ids) != size || !all(ids %in% colnames(draws))) .invalid("Missing retained selection sources.")
    draws[, ids, drop = FALSE]
  }
  # Store only fixed kernels and the draw-specific loading columns.
  # Each consumer requests the block it needs, without copying K by K
  # covariances for every retained draw.
  covariance <- function(blocks, fixed = zero) {
    columns <- which(s$owner %in% blocks)
    roots <- if (is.null(scales)) list(tau) else scales
    index <- if (is.null(scales)) rep(1L,length(columns)) else s$owner[columns]
    structure(list(kernels=kernels[columns], weights=weights[, columns, drop=FALSE],
                   roots=roots, index=index, fixed=fixed), class = "selection_covariances")
  }
  retained <- innovations <- G_blocks <- setNames(vector("list", length(s$keys)), s$keys)
  for (j in seq_along(s$keys)) {
    if (s$source_roles[j] == "integrate") {
      G_blocks[[j]] <- covariance(j)
      next
    }
    columns <- which(s$owner == j)
    index <- if (observed) s$membership[[j]]
    cf <- if (observed && !is.null(s$coef_factor)) s$coef_factor[[j]]
    gf <- if (observed && !is.null(s$group_factor)) s$group_factor[[j]]
    size_j <- if (!is.null(index)) max(index) else if (!is.null(cf)) cf$G * cf$p else if (!is.null(gf)) gf$G else k
    innovation <- noise(paste0("context", j), size_j)
    innovations[[j]] <- innovation
    scale_mat <- if (is.null(scales)) tau else scales[[j]]
    if (!is.null(index)) {
      z <- sqrt(weights[, columns]) * innovation[, index, drop = FALSE]
      retained[[j]] <- z * scale_mat
    } else if (!is.null(cf)) {
      if (!is.double(weights)) storage.mode(weights) <- "double"
      if (!is.double(scale_mat)) storage.mode(scale_mat) <- "double"
      if (!is.double(innovation)) storage.mode(innovation) <- "double"
      w_sub <- weights[, columns, drop = FALSE]
      raw_mat <- innovation
      if (!cf$diag_K) {
        for (c_idx in seq_len(cf$p)) {
          cols_c <- (seq_len(cf$G) - 1L) * cf$p + c_idx
          raw_mat[, cols_c] <- tcrossprod(raw_mat[, cols_c, drop = FALSE], cf$L)
        }
      }
      ret_j <- matrix(0, n, k)
      ones_np <- if (cf$p > 1L) matrix(1, n, cf$p) else NULL
      for (g in seq_len(cf$G)) {
        rows_g <- which(cf$index == g)
        if (!length(rows_g)) next
        cols_g <- (g - 1L) * cf$p + seq_len(cf$p)
        if (cf$p == 1L) {
          B_g <- matrix(sqrt(pmax(0, w_sub[, 1L])) * raw_mat[, cols_g], nrow = n, ncol = 1L)
        } else {
          B_g <- .Call(C_rm_reconstruct_retained, as.integer(cf$p), cf$C_basis,
                       w_sub, ones_np, raw_mat[, cols_g, drop = FALSE])
        }
        if (cf$diag_K && !cf$unit_diag) B_g <- B_g * cf$g_sqrt[g]
        ret_j[, rows_g] <- tcrossprod(B_g, cf$Z[rows_g, , drop = FALSE]) * scale_mat[, rows_g, drop = FALSE]
      }
      retained[[j]] <- ret_j
    } else if (!is.null(gf)) {
      u_g <- tcrossprod(innovation, gf$L)
      z <- sqrt(weights[, columns]) * u_g[, gf$index, drop = FALSE]
      retained[[j]] <- z * scale_mat
    } else {
      if (!is.double(weights)) storage.mode(weights) <- "double"
      if (!is.double(scale_mat)) storage.mode(scale_mat) <- "double"
      if (!is.double(innovation)) storage.mode(innovation) <- "double"
      blocks <- if (isTRUE(observed) && !is.null(s$retained_blocks) && !is.null(s$retained_blocks[[j]])) {
        s$retained_blocks[[j]]
      } else {
        lapply(.dependency_blocks(Reduce("+", lapply(kernels[columns], abs), init = matrix(0, k, k))), sort)
      }
      w_sub <- weights[, columns, drop = FALSE]
      if (length(blocks) == 1L && length(blocks[[1L]]) == k && identical(blocks[[1L]], seq_len(k))) {
        retained[[j]] <- .Call(C_rm_reconstruct_retained, as.integer(k),
                               kernels[columns], w_sub, scale_mat, innovation)
      } else {
        ret_j <- matrix(0, n, k)
        for (rows_b in blocks) {
          m_b <- length(rows_b)
          if (m_b == 1L) {
            k_vals <- vapply(kernels[columns], function(K) K[rows_b, rows_b], numeric(1))
            ret_j[, rows_b] <- sqrt(pmax(0, as.numeric(w_sub %*% k_vals))) *
              innovation[, rows_b] * scale_mat[, rows_b]
          } else {
            sub_k <- lapply(kernels[columns], function(K) {
              km <- K[rows_b, rows_b, drop = FALSE]
              if (!is.double(km)) storage.mode(km) <- "double"
              km
            })
            ret_j[, rows_b] <- .Call(C_rm_reconstruct_retained, as.integer(m_b),
                                     sub_k, w_sub,
                                     scale_mat[, rows_b, drop = FALSE],
                                     innovation[, rows_b, drop = FALSE])
          }
        }
        retained[[j]] <- ret_j
      }
    }
    location <- location + retained[[j]]
  }
  integrated <- which(s$source_roles == "integrate")
  G <- covariance(integrated)
  retained_cov <- covariance(s$retained)
  latent <- location
  location <- .bias_shift(a, draws, location)
  total <- covariance(integrated, V)
  sampled_error <- NULL
  candidate <- location
  if (s$sampling && !skip_reconstruction) {
    eps <- noise("samplingContext", 2*k)
    if (!is.double(eps)) storage.mode(eps) <- "double"
    sampled_error <- matrix(0, n, k)
    candidate <- matrix(0, n, k)
    for (j in s$partition) {
      v <- V[j, j, drop = FALSE]
      g_kernels <- lapply(G$kernels, function(km) {
        sub <- km[j, j, drop = FALSE]
        if (!is.double(sub)) storage.mode(sub) <- "double"
        sub
      })
      g_roots <- lapply(G$roots, function(rm) {
        sub <- rm[, j, drop = FALSE]
        if (!is.double(sub)) storage.mode(sub) <- "double"
        sub
      })
      g_w <- G$weights
      if (!is.double(g_w)) storage.mode(g_w) <- "double"
      loc_j <- location[, j, drop = FALSE]
      if (!is.double(loc_j)) storage.mode(loc_j) <- "double"
      part <- .Call(C_rm_reconstruct_sampling,
                    v, as.numeric(a$y[j]), g_kernels, g_w, g_roots,
                    as.integer(G$index - 1L), loc_j,
                    eps[, j, drop = FALSE], eps[, k + j, drop = FALSE],
                    isTRUE(observed))
      sampled_error[, j] <- part$e
      candidate[, j] <- part$candidate
    }
  }
  list(location = candidate, cov = if (s$sampling) G else total,
       latent_location = latent, sampled_error = sampled_error, V = if (s$sampling) zero else V,
       G = G, G_blocks = G_blocks, retained_blocks = retained, innovations = innovations, retained_cov = retained_cov, mean = location, total = total)
}

# See `.selection_joint()` for the model and derivation.
.selection_args <- function(a, draws, i, rows, location, covariance) {
  s <- a$selection
  b <- a$bias
  member <- draws[i, "bias_indicator"]
  omega <- draws[i, sprintf("omega[%d]", seq_len(ncol(s$ranks)))]
  bin <- b$region[rows]
  bin[b$exempt[rows]] <- 0L
  settings <- .selection_options(a, s$best[member])
  if (s$best[member] && length(unique(s$publication_groups[rows])) > 1L) {
    settings[2L] <- 2
    settings <- c(settings, s$publication_groups[rows])
  }
  refl <- if (!is.null(b$reflected_by_branch)) b$reflected_by_branch[member, ] else b$reflected_flags
  lapply(list(location, covariance, a$se[rows], b$z[-c(1L,length(b$z))],
              omega, s$ranks[member, ], bin, settings, refl), as.numeric)
}

# See `.selection_joint()` for the model and derivation.
.selection_native <- function(y, args, normalizer = TRUE) {
  tryCatch(.Call(C_rm_selection, as.numeric(y), args, normalizer),
    error = function(e) stop(errorCondition(conditionMessage(e),
      class = c("RoBMA_selection_integration_error", "RoBMA_numerical_unavailable"), call = NULL)))
}

# See `.selection_joint()` for the model and derivation.
.selection_rows <- function(a, y, indices, parameters, normalizer) {
  threads <- .selection_threads(a)
  # Cap working storage for bound argument arrays even when callers
  # pass the whole posterior. No reduction changes order across threads.
  step <- max(1L, min(2048L, floor(2^22 / (3*length(y)^2))))
  out <- numeric(length(indices))
  if (!length(out)) return(out)
  for (start in seq(1L, length(out), by=step)) {
    batch <- start:min(length(out),start+step-1L)
    args <- lapply(indices[batch], parameters)
    out[batch] <- tryCatch(.Call(C_rm_selection_batch, as.numeric(y), args, normalizer, as.integer(threads)),
      error=function(e) stop(errorCondition(conditionMessage(e),
        class=c("RoBMA_selection_integration_error","RoBMA_numerical_unavailable"),call=NULL)))
  }
  out
}

# See `.selection_joint()` for the model and derivation.
.selection_eval_block <- function(a, draws, rows, indices, loc_mat, covariance,
                                  normalizer, known = NULL, G_cov = NULL, eps = NULL, aligned = FALSE,
                                  control = a$selection$control) {
  if (!length(indices)) return(numeric(0))
  s <- a$selection
  b <- a$bias
  threads <- .selection_threads(a)
  bins <- ncol(s$ranks)
  bin <- b$region[rows]
  bin[b$exempt[rows]] <- 0L
  pub_groups <- if (length(unique(s$publication_groups[rows])) > 1L) {
    as.numeric(s$publication_groups[rows])
  } else NULL
  as_dbl_mat <- function(x) {
    if (!is.double(x)) storage.mode(x) <- "double"
    x
  }
  cov_sub <- function(cov_obj, idx) {
    list(
      fixed = as_dbl_mat(cov_obj$fixed[rows, rows, drop = FALSE]),
      kernels = lapply(cov_obj$kernels, function(km) as_dbl_mat(km[rows, rows, drop = FALSE])),
      weights = as_dbl_mat(cov_obj$weights[idx, , drop = FALSE]),
      roots = lapply(cov_obj$roots, function(rm) as_dbl_mat(rm[idx, rows, drop = FALSE])),
      root_index = as.integer(cov_obj$index - 1L)
    )
  }
  step <- max(1L, min(4096L, floor(2^24 / max(1, length(rows)^2))))
  out <- numeric(length(indices))
  omega_cols <- sprintf("omega[%d]", seq_len(bins))
  opt_base <- as.numeric(.selection_options(a, FALSE, control))
  ranks_mat <- as_dbl_mat(s$ranks)
  for (start in seq(1L, length(out), by = step)) {
    batch <- start:min(length(out), start + step - 1L)
    idx <- indices[batch]
    cs <- cov_sub(covariance, idx)
    spec <- list(
      y = as.numeric(a$y[rows]),
      se = as.numeric(a$se[rows]),
      cuts = as.numeric(b$z[-c(1L, length(b$z))]),
      reflected = if (!is.null(b$reflected_by_branch)) as_dbl_mat(b$reflected_by_branch) else as.numeric(b$reflected_flags),
      bin = as.numeric(bin),
      pub_groups = pub_groups,
      best = as.logical(s$best),
      ranks = ranks_mat,
      opt_base = opt_base,
      branch = as.integer(draws[idx, "bias_indicator"]),
      omega = as_dbl_mat(draws[idx, omega_cols, drop = FALSE]),
      loc = as_dbl_mat(if (aligned) loc_mat[batch, , drop = FALSE] else loc_mat[idx, rows, drop = FALSE]),
      fixed = cs$fixed,
      kernels = cs$kernels,
      weights = cs$weights,
      roots = cs$roots,
      root_index = cs$root_index,
      known = if (!normalizer && !is.null(known)) as_dbl_mat(known) else NULL,
      g_kernels = NULL, g_weights = NULL, g_roots = NULL, g_root_index = NULL,
      eps = NULL
    )
    if (!normalizer && !is.null(known)) {
      gs <- cov_sub(G_cov, idx)
      spec$g_kernels <- gs$kernels
      spec$g_weights <- gs$weights
      spec$g_roots <- gs$roots
      spec$g_root_index <- gs$root_index
      spec$eps <- as_dbl_mat(eps[idx, , drop = FALSE])
    }
    out[batch] <- tryCatch(
      .Call(C_rm_selection_eval_block, spec, isTRUE(normalizer), as.integer(threads)),
      error = function(e) stop(errorCondition(conditionMessage(e),
        class = c("RoBMA_selection_integration_error", "RoBMA_numerical_unavailable"), call = NULL))
    )
  }
  out
}

# See `.selection_joint()` for the model and derivation.
.selection_log_norm <- function(a, draws, location, covariance) {
  s <- a$selection
  selection_cache_info(component = "exact")
  out <- matrix(0, nrow(draws), length(s$partition))
  at <- which(a$bias$kind[draws[, "bias_indicator"]] == "selection")
  for (h in seq_along(s$partition)) {
    j <- s$partition[[h]]
    if (inherits(covariance, "selection_covariances")) {
      out[at, h] <- .selection_eval_block(a, draws, j, at, location, covariance, TRUE)
    } else {
      out[at, h] <- .selection_rows(a, a$y[j], at, function(i) {
        .selection_args(a, draws, i, j, location[i, j], .covariance_slice(covariance, i, j))
      }, TRUE)
    }
  }
  out
}

# Bound the dense working set without changing the order or number of
# draws. A fit with many estimates must not retain one covariance per
# posterior row for every random source throughout a deletion or bridge.
.selection_batches <- function(a, n) {
  k <- length(a$y)
  step <- max(1, floor(2^25 / (k^2 * (3 + length(a$selection$keys)))))
  if (n <= step) return(NULL)
  split(seq_len(n), ceiling(seq_len(n) / step))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint likelihood of selected Gaussian blocks
#'
#' Used by `.joint_log_lik()`. `.selection_log_norm()` also exposes the log masses by block.
#'
#' @section Model and estimand of the joint selected likelihood:
#' At a fixed draw let \eqn{\mu} include the retained random effects.
#' Before publication \eqn{Y=\mu+u+e} with independent \eqn{u\sim N(0,G)}
#' and \eqn{e\sim N(0,V)}. Write \eqn{W} for the product of eligible bin
#' weights, or the product of weights at the smallest eligible p-value
#' in each publication. Empty events and ordinary branches have weight one.
#' With sampling integrated, the density for a block is
#' \deqn{p(y)=\phi_M(y-\mu)W(y)/A(\mu,M),\quad M=G+V,\quad A(c,K)=E_{X\sim N(c,K)} W(X).}
#' With sampling conditioned, tilt the law given \eqn{e} by
#' \eqn{W(Y)/A(\mu+e,G)} and keep the Gaussian error prior. The target here
#' is the joint log likelihood contribution at the supplied auxiliary draw.
#'
#' @section Derivation:
#' 1. `.selection_frame()` supplies `mean` and `total`. `.selection_eval_block()`
#'    assembles each block, its original SEs, branch ranks and observed bins.
#'    For \eqn{k} rows and \eqn{r=y-\mu}, the Gaussian term is
#'    \deqn{\log\phi_M(r)=-[k\log(2\pi)+\log|M|+r^\top M^{-1}r]/2.}
#' 2. For conditioned sampling factor the Gaussian base into the marginal
#'    law of \eqn{Y} and the conditional error law given \eqn{Y}. Represent
#'    the latter by standard innovations `eps` as in `reconstruct_sampling_block_batch()`.
#'    In these coordinates the Gaussian innovation prior is outside the score.
#'    The likelihood relative to that prior is
#'    \deqn{\phi_M(r)W(y)/A(\mu+e^*(y,\mathrm{eps}),G).}
#'    Integrating over the innovations averages the reciprocal normalizer.
#'    A deterministic candidate coordinate retains the exact observed bin.
#' 3. `rm_selection_eval_block()` evaluates the log density or just
#'    \eqn{\log A} at the supplied candidate law. `.selection_log_norm()`
#'    leaves inactive draws at zero. Sum block log densities over `parts`,
#'    applying the observation power to the entire normalized log density
#'    for an independently weighted singleton. If the draws contain its estimate-level
#'    effect, the power is one, and `.selection_repetitions()` adds
#'    \eqn{(w_i-1)\log L_i} for the repetitions with this effect integrated out.
#'
#' @section What must not change:
#' Keep the marginal Gaussian density with covariance \eqn{G+V} even
#' when selection conditions on the error. A joint score generally differs
#' from a sum of estimate deletion scores.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-selection-cache.R`, `tests/testthat/test-restored-abilities.R` and `tests/testthat/test-maths-reconstruction.R`.
#'
#' @param a,draws Prepared analysis and parameter draws.
#' @param location,tau Regression locations before bias and heterogeneity scales.
#' @param blocks Optional indices of complete event blocks.
#' @return One joint log contribution per draw.
#' @noRd
.selection_joint <- function(a, draws, location, tau, blocks = NULL) {
  batches <- .selection_batches(a, nrow(draws))
  if (length(batches)) {
    return(unlist(lapply(batches, function(ix) {
      .selection_joint(a, draws[ix,,drop=FALSE], location[ix,,drop=FALSE], tau[ix,,drop=FALSE], blocks = blocks)
    }), use.names = FALSE))
  }
  s <- a$selection
  frame <- .selection_frame(a, draws, location, tau, skip_reconstruction = TRUE)
  out <- numeric(nrow(draws))
  k <- ncol(location)
  all_rows <- seq_len(nrow(draws))
  if (s$sampling) innovation <- draws[, .auxiliary_names(a, "samplingContext"), drop = FALSE]
  parts <- if (is.null(blocks)) s$partition else s$partition[blocks]
  power <- .selection_power(a)
  for (j in parts) {
    # Only blocks of one estimate have a weight.
    out <- out + power[j[1L]] * .selection_eval_block(
      a, draws, j, all_rows, frame$mean, frame$total, FALSE,
      known = if (s$sampling) s$known[j, j, drop = FALSE] else NULL,
      G_cov = if (s$sampling) frame$G else NULL,
      eps = if (s$sampling) innovation[, c(j, k + j), drop = FALSE] else NULL
    )
  }
  others <- .selection_repetitions(a, draws, frame, tau, unlist(parts))
  if (is.null(others)) out else out + rowSums(others)
}

# Weighted estimates whose estimate-level effect publication conditions on
# Model and estimand in `.selection_repetitions()`.
.selection_repeated <- function(a) {
  if (is.null(a$weights) || is.null(a$selection) || a$selection$roles[["estimate"]] != "condition") return(integer())
  which(a$weights != 1)
}

# Powers of the rows given their retained effects. Only one repetition of an estimate has the sampled effect.
# Model and estimand in `.selection_repetitions()`.
.selection_power <- function(a) replace(.case_power(a), .selection_repeated(a), 1)

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Additional repetitions of weighted selected estimates
#'
#' Added to the scores given the sampled effects in `.selection_joint()`, `log_lik.brma()` and `.selection_cluster_score()`.
#'
#' @section Model and estimand of the repetition scores:
#' A weight \eqn{w_i} counts an estimate as \eqn{w_i} repetitions, each with its own estimate-level effect and sampling error.
#' If publication conditions on the estimate-level effect, the draws contain it for one repetition. With \eqn{L_i} the
#' density of a repetition with this effect integrated out, given the other retained effects, the others contribute
#' \deqn{(w_i-1)\log L_i.}
#'
#' @section Derivation:
#' 1. Subtract the retained estimate-level effect from `frame$mean`. Its SD is `.within()`.
#' 2. Orient outcomes and means by the sign of the selection. `selected_repetition()` gives \eqn{\log L_i}, as in the graph.
#'
#' @section What must not change:
#' This and `.selection_power()` give the density of the graph in `.selection_graph()`.
#'
#' @section Decisions:
#' `2026-12-31-weights-repeat-estimate-effects`
#'
#' @section Checks:
#' `tests/testthat/test-selection-weights.R`
#'
#' @param a,draws Prepared analysis and parameter draws.
#' @param frame Frame from `.selection_frame()` at these draws.
#' @param tau Heterogeneity by draw and estimate.
#' @param rows Estimates to include.
#' @return Matrix of log scores by draw and estimate, zero without additional repetitions, or NULL.
#' @noRd
.selection_repetitions <- function(a, draws, frame, tau, rows = seq_along(a$y)) {
  repeated <- intersect(.selection_repeated(a), rows)
  if (!length(repeated)) return(NULL)
  b <- a$bias
  bins <- length(b$cuts) - 1L
  omega <- draws[, sprintf("omega[%d]", seq_len(bins)), drop = FALSE]
  mean <- b$sign * (frame$mean - frame$retained_blocks$estimate)[, repeated, drop = FALSE]
  sd <- .within(a, draws, tau)[, repeated, drop = FALSE]
  storage.mode(omega) <- storage.mode(mean) <- storage.mode(sd) <- "double"
  score <- .Call(C_rm_selected_repetitions, as.double(b$sign * a$y[repeated]), mean, sd, matrix(rep(as.double(a$se[repeated]^2), each = nrow(mean)), nrow(mean)), as.double(a$se[repeated]),
                 as.double(b$z[2:bins]), omega, as.integer(ifelse(b$exempt, 0L, b$region))[repeated])
  if (anyNA(score)) .numeric_error("A selection normalizer is outside numeric range.")
  out <- matrix(0, nrow(draws), length(a$y))
  out[, repeated] <- sweep(score, 2L, a$weights[repeated] - 1, "*")
  out
}

#' @name selection_covariances
#' @title Access selection covariance matrices
#'
#' @description Count the rows of covariance weights or reconstruct the
#' covariance for one row.
#'
#' @param x A selection covariance record.
#'
#' @param i Index of the draw.
#'
#' @param ... Unused.
#'
#' @return The number of rows or a covariance matrix.
#'
#' @keywords internal
#' @order 1
#' @rdname selection_covariances
#' @method length selection_covariances
length.selection_covariances <- function(x) nrow(x$weights)

#' @rdname selection_covariances
#' @method [[ selection_covariances
#' @order 2
`[[.selection_covariances` <- function(x, i, ...) .covariance_slice(x, i, seq_len(nrow(x$fixed)))

# See `.selection_frame()` for the model and derivation.
.covariance_slice <- function(x, i, j) {
  if (!inherits(x, "selection_covariances")) return(x[[i]][j,j,drop=FALSE])
  M <- x$fixed[j,j,drop=FALSE]
  for (column in seq_along(x$kernels)) {
    sd <- x$roots[[x$index[column]]][i,j]
    M <- M + x$weights[i,column] * tcrossprod(sd) * x$kernels[[column]][j,j,drop=FALSE]
  }
  M
}
