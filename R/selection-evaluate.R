# All inputs are on the physical scale. Retained sources shift the
# conditional mean. Only integrated variation enters the normalizer.
.selection_frame <- function(a, draws, location, tau, observed = TRUE) {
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
  retained <- G_blocks <- setNames(vector("list", length(s$keys)), s$keys)
  G <- retained_cov <- rep(list(zero), n)
  for (j in seq_along(s$keys)) {
    columns <- which(s$owner == j)
    if (!is.null(scales)) tau <- scales[[j]]
    condition <- s$source_roles[j] == "condition"
    if (condition) {
      index <- if (observed) s$membership[[j]]
      innovation <- noise(paste0("context",j), if (is.null(index)) k else max(index))
      effect <- matrix(0, n, k)
    } else G_blocks[[j]] <- vector("list", n)
    for (i in seq_len(n)) {
      shape <- zero
      for (m in columns) shape <- shape + weights[i, m] * kernels[[m]]
      if (condition) {
        u <- if (is.null(index)) .Call(C_rm_project, shape, innovation[i, ]) else
          sqrt(weights[i, columns]) * innovation[i,index]
        effect[i, ] <- tau[i, ] * u
        retained_cov[[i]] <- retained_cov[[i]] + shape * tcrossprod(tau[i, ])
      } else {
        value <- shape * tcrossprod(tau[i, ])
        G_blocks[[j]][[i]] <- value
        G[[i]] <- G[[i]] + value
      }
    }
    if (condition) {
      retained[[j]] <- effect
      location <- location + effect
    }
  }
  latent <- location
  location <- .bias_shift(a, draws, location)
  total <- lapply(G, function(g) V + g)
  sampled_error <- NULL
  if (s$sampling) {
    eps <- noise("samplingContext", 2*k)
    sampled_error <- matrix(0, n, k)
    for (j in s$partition) {
      v <- V[j,j,drop = FALSE]
      for (i in seq_len(n)) {
        e <- .Call(C_rm_project, v, eps[i,j])
        if (observed) {
          g <- G[[i]][j,j,drop=FALSE]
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
  candidate <- if (s$sampling) location + sampled_error else location
  if (s$sampling && observed) {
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
  lapply(list(location, covariance, a$se[rows], b$z[-c(1L,length(b$z))],
              omega, s$ranks[member, ], bin, .selection_options(a, s$best[member])), as.numeric)
}

.selection_native <- function(y, args, normalizer = TRUE) {
  tryCatch(.Call(C_rm_selection, as.numeric(y), args, normalizer),
    error = function(e) stop(errorCondition(conditionMessage(e),
      class = c("RoBMA_selection_integration_error", "RoBMA_numerical_unavailable"), call = NULL)))
}

.selection_log_norm <- function(a, draws, location, covariance) {
  s <- a$selection
  out <- matrix(0, nrow(draws), length(s$partition))
  for (h in seq_along(s$partition)) {
    j <- s$partition[[h]]
    for (i in seq_len(nrow(draws))) {
      if (a$bias$kind[draws[i, "bias_indicator"]] != "selection") next
      args <- .selection_args(a, draws, i, j, location[i,j], covariance[[i]][j,j,drop = FALSE])
      out[i,h] <- .selection_native(a$y[j], args)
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

.selection_joint <- function(a, draws, location, tau) {
  batches <- .selection_batches(a, nrow(draws))
  if (length(batches)) {
    return(unlist(lapply(batches, function(ix) {
      .selection_joint(a, draws[ix,,drop=FALSE], location[ix,,drop=FALSE], tau[ix,,drop=FALSE])
    }), use.names = FALSE))
  }
  s <- a$selection
  frame <- .selection_frame(a, draws, location, tau)
  out <- numeric(nrow(draws))
  k <- ncol(location)
  if (s$sampling) innovation <- draws[, .auxiliary_names(a, "samplingContext"), drop = FALSE]
  for (j in s$partition) {
    for (i in seq_len(nrow(draws))) {
      args <- .selection_args(a, draws, i, j, frame$mean[i,j], frame$total[[i]][j,j,drop=FALSE])
      if (s$sampling) args <- c(args, list(as.numeric(s$known[j,j,drop=FALSE]),
        as.numeric(frame$G[[i]][j,j,drop=FALSE]), as.numeric(innovation[i,c(j,k+j)])))
      out[i] <- out[i] + .selection_native(a$y[j], args, FALSE)
    }
  }
  out
}
