# All inputs are on the physical scale. Retained sources shift the
# conditional mean. Only integrated variation enters the normalizer.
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
      kernels[[2L]] <- outer(a$cluster, a$cluster, "==") * 1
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
  retained <- G_blocks <- setNames(vector("list", length(s$keys)), s$keys)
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
       G = G, G_blocks = G_blocks, retained_blocks = retained, retained_cov = retained_cov, mean = location, total = total)
}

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

.selection_native <- function(y, args, normalizer = TRUE) {
  tryCatch(.Call(C_rm_selection, as.numeric(y), args, normalizer),
    error = function(e) stop(errorCondition(conditionMessage(e),
      class = c("RoBMA_selection_integration_error", "RoBMA_numerical_unavailable"), call = NULL)))
}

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

.selection_eval_block <- function(a, draws, rows, indices, loc_mat, covariance,
                                  normalizer, known = NULL, G_cov = NULL, eps = NULL) {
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
  opt_base <- as.numeric(.selection_options(a, FALSE))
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
      loc = as_dbl_mat(loc_mat[idx, rows, drop = FALSE]),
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
  power <- .case_power(a)
  for (j in parts) {
    # Only blocks of one estimate have a weight.
    out <- out + power[j[1L]] * .selection_eval_block(
      a, draws, j, all_rows, frame$mean, frame$total, FALSE,
      known = if (s$sampling) s$known[j, j, drop = FALSE] else NULL,
      G_cov = if (s$sampling) frame$G else NULL,
      eps = if (s$sampling) innovation[, c(j, k + j), drop = FALSE] else NULL
    )
  }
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

.covariance_slice <- function(x, i, j) {
  if (!inherits(x, "selection_covariances")) return(x[[i]][j,j,drop=FALSE])
  M <- x$fixed[j,j,drop=FALSE]
  for (column in seq_along(x$kernels)) {
    sd <- x$roots[[x$index[column]]][i,j]
    M <- M + x$weights[i,column] * tcrossprod(sd) * x$kernels[[column]][j,j,drop=FALSE]
  }
  M
}
