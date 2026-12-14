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
    innovation <- noise(paste0("context",j), if (is.null(index)) k else max(index))
    if (is.null(index)) {
      z <- matrix(0, n, k)
      for (i in seq_len(n)) {
        shape <- zero
        for (m in columns) shape <- shape + weights[i, m] * kernels[[m]]
        z[i,] <- .Call(C_rm_project, shape, innovation[i, ])
      }
    } else z <- sqrt(weights[,columns]) * innovation[, index, drop = FALSE]
    retained[[j]] <- z * if (is.null(scales)) tau else scales[[j]]
    location <- location + retained[[j]]
  }
  integrated <- which(s$source_roles == "integrate")
  G <- covariance(integrated)
  retained_cov <- covariance(s$retained)
  latent <- location
  location <- .bias_shift(a, draws, location)
  total <- covariance(integrated, V)
  sampled_error <- NULL
  if (s$sampling && !skip_reconstruction) {
    eps <- noise("samplingContext", 2*k)
    sampled_error <- matrix(0, n, k)
    for (j in s$partition) {
      v <- V[j,j,drop = FALSE]
      for (i in seq_len(n)) {
        e <- .Call(C_rm_project, v, eps[i,j])
        if (observed) {
          g <- .covariance_slice(G, i, j)
          u <- .Call(C_rm_project, g, eps[i,k+j])
          r <- a$y[j] - location[i,j] - e - u
          e <- e + drop(v %*% solve(v + g, r))
          fixed <- diag(g) == 0
          if (any(fixed)) e[fixed] <- (a$y[j] - location[i,j])[fixed]
        }
        sampled_error[i,j] <- e
      }
    }
  }
  candidate <- if (!is.null(sampled_error)) location + sampled_error else location
  if (!is.null(sampled_error) && observed) {
    for (i in seq_len(n)) {
      fixed <- diag(G[[i]]) == 0
      candidate[i,fixed] <- a$y[fixed]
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
  lapply(list(location, covariance, a$se[rows], b$z[-c(1L,length(b$z))],
              omega, s$ranks[member, ], bin, settings), as.numeric)
}

.selection_native <- function(y, args, normalizer = TRUE) {
  tryCatch(.Call(C_rm_selection, as.numeric(y), args, normalizer),
    error = function(e) stop(errorCondition(conditionMessage(e),
      class = c("RoBMA_selection_integration_error", "RoBMA_numerical_unavailable"), call = NULL)))
}

.selection_rows <- function(a, y, indices, parameters, normalizer) {
  threads <- RoBMA.get_option("native_threads")
  if (is.na(threads)) threads <- if (isTRUE(a$parallel)) RoBMA.get_option("max_cores") else 1L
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

.selection_log_norm <- function(a, draws, location, covariance) {
  s <- a$selection
  selection_cache_info(component = "exact")
  out <- matrix(0, nrow(draws), length(s$partition))
  for (h in seq_along(s$partition)) {
    j <- s$partition[[h]]
    at <- which(a$bias$kind[draws[, "bias_indicator"]] == "selection")
    out[at,h] <- .selection_rows(a, a$y[j], at, function(i) {
      .selection_args(a, draws, i, j, location[i,j], .covariance_slice(covariance, i, j))
    }, TRUE)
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

.selection_joint <- function(a, draws, location, tau) {
  batches <- .selection_batches(a, nrow(draws))
  if (length(batches)) {
    return(unlist(lapply(batches, function(ix) {
      .selection_joint(a, draws[ix,,drop=FALSE], location[ix,,drop=FALSE], tau[ix,,drop=FALSE])
    }), use.names = FALSE))
  }
  s <- a$selection
  frame <- .selection_frame(a, draws, location, tau, skip_reconstruction = TRUE)
  out <- numeric(nrow(draws))
  k <- ncol(location)
  if (s$sampling) innovation <- draws[, .auxiliary_names(a, "samplingContext"), drop = FALSE]
  for (j in s$partition) {
    out <- out + .selection_rows(a, a$y[j], seq_len(nrow(draws)), function(i) {
      args <- .selection_args(a, draws, i, j, frame$mean[i,j], .covariance_slice(frame$total, i, j))
      if (s$sampling) args <- c(args, list(as.numeric(s$known[j,j,drop=FALSE]),
        as.numeric(.covariance_slice(frame$G, i, j)), as.numeric(innovation[i,c(j,k+j)])))
      args
    }, FALSE)
  }
  out
}

length.selection_covariances <- function(x) nrow(x$weights)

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
