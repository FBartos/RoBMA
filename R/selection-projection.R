# Project the complete event. Conditioning on a query fixes one outcome
# while retaining every sibling in the publication normalizer.
.selection_z_target <- function(a) {
  s <- a$selection
  list(fitted = if (any(s$best)) "best" else "product",
       publication_groups = s$publication_groups, source_roles = s$source_roles,
       row_index = seq_along(a$y), sampling_structure =
         if (any(s$known[row(s$known) != col(s$known)] != 0)) "correlated" else "diagonal")
}

.projection_rule <- function(d, order, seed) {
  if (d == 0L) return(list(nodes = matrix(0, 0, 1), weights = 1))
  if (d == 1L) {
    rule <- .hermite_rule(order)
    return(list(nodes = matrix(rule[,1], 1L), weights = exp(rule[,2] + stats::dnorm(rule[,1], log = TRUE))))
  }
  # A separate shift for every axis. No interaction with the R RNG.
  primes <- integer()
  n <- 2L
  while (length(primes) < d) {
    if (!any(n %% primes == 0)) primes <- c(primes, n)
    n <- n + 1L
  }
  nodes <- matrix(0, d, order)
  for (j in seq_len(d)) {
    base <- primes[j]
    index <- seq_len(order)
    place <- 1
    while (any(index)) {
      place <- place / base
      nodes[j,] <- nodes[j,] + place * (index %% base)
      index <- index %/% base
    }
    nodes[j,] <- (nodes[j,] + sqrt(base) * (seed + .5)) %% 1
  }
  list(nodes = stats::qnorm(nodes), weights = rep(1/order, order))
}

.project_event <- function(args, H, I, axis, z, side, control) {
  # c denotes retained variation. For fixed y_i the Gaussian law of
  # c | y_i differs from the original Gaussian population. Integrate
  # A(c | y_i)/A(c) under that conditional law.
  m <- args[[1L]]
  se <- args[[3L]][axis]
  total <- H[axis,axis] + I[axis,axis]
  y <- se * z
  base <- stats::dnorm(y, m[axis], sqrt(total)) * se
  if (all(args[[5L]] == 1) || all(diag(I)[args[[7L]] != 0] == 0)) return(base)
  sign <- args[[8L]][1L]
  cuts <- args[[4L]]
  reflected <- args[[9L]]
  rank <- 1L + vapply(seq_along(z), function(j) {
    eq <- sign * z[j] == cuts
    tie <- if (side[j] != 0L) (sign * side[j] < 0L) else (reflected != 0)
    sum(sign * z[j] < cuts | (eq & tie))
  }, 0L)
  # In product selection a zero-weight step contributes exactly zero.
  # For a best-result rule another eligible sibling can still win, but
  # only at a better rank in the same publication.
  possible <- rep(TRUE, length(z))
  if (args[[7L]][axis] != 0) {
    possible <- args[[5L]][rank] > 0
    if (args[[8L]][2L] > 0) {
      other <- which(args[[7L]] != 0 & seq_along(m) != axis)
      if (args[[8L]][2L] == 2) {
        group <- args[[8L]][7L + seq_along(m)]
        other <- other[group[other] == group[axis]]
      }
      if (length(other)) {
        best <- min(args[[6L]][args[[5L]] > 0])
        possible <- possible | args[[6L]][rank] >= best
      }
    }
  }
  if (!any(possible)) return(numeric(length(z)))
  # Fixing a row at its bin representative avoids losing a one-sided limit
  # when the outcome is mapped from z back into the original units.
  representatives <- c(cuts[1L] + 1, (cuts[-1L] + cuts[-length(cuts)]) / 2, cuts[length(cuts)] - 1)
  fixed <- sign * se * representatives[rank]
  center <- m + tcrossprod(H[,axis]/total, y-m[axis])
  residual <- H - tcrossprod(H[,axis])/total
  e <- eigen(residual, symmetric = TRUE)
  active <- e$values > max(abs(H)) * 64 * length(m) * .Machine$double.eps
  root <- sweep(e$vectors[,active,drop=FALSE], 2L, sqrt(e$values[active]), "*")
  d <- ncol(root)
  ratio <- if (I[axis,axis] > 0) I[,axis]/I[axis,axis] else numeric(length(m))
  conditional <- I - tcrossprod(ratio)*I[axis,axis]
  conditional[axis,] <- conditional[,axis] <- 0
  args[[2L]] <- as.numeric(I)
  inner <- args
  inner[[2L]] <- as.numeric(conditional)
  point <- numeric(length(m))
  integrate <- function(rule) {
    result <- numeric(length(z))
    for (q in seq_along(rule$weights)) {
      context <- center + drop(root %*% rule$nodes[,q])
      candidate <- context + tcrossprod(ratio, y-context[axis,])
      candidate[axis,] <- fixed
      if (I[axis,axis] == 0) context[axis,] <- fixed
      for (j in which(possible)) {
        args[[1L]] <- context[,j]
        inner[[1L]] <- candidate[,j]
        result[j] <- result[j] + rule$weights[q] * exp(.selection_native(point, inner) -
                                                         .selection_native(point, args))
      }
    }
    result * base
  }
  if (!d) return(integrate(.projection_rule(0L, 1L, 1L)))
  last <- NULL
  orders <- if (d == 1L) c(9L, 15L, 25L, 41L, 67L, 105L) else {
    n <- control$points_per_scramble
    while (max(n) < control$max_points_per_scramble) n <- c(n, min(2 * max(n), control$max_points_per_scramble))
    n
  }
  for (order in orders) {
    reps <- if (d == 1L) 1L else control$scrambles
    draws <- matrix(0, length(z), reps)
    for (i in seq_len(reps)) draws[,i] <- integrate(.projection_rule(d, order, control$seed + i))
    current <- rowMeans(draws)
    scale <- max(current)
    error <- if (reps == 1L) 0 else 2.36 * max(apply(draws, 1L, stats::sd)) / sqrt(reps)
    if ((!is.null(last) || length(orders) == 1L) && error <= control$relative_tolerance * scale &&
        (is.null(last) || max(abs(current-last)) <= control$relative_tolerance * scale)) return(current)
    last <- current
  }
  .unsupported("A selection projection outside the requested integration tolerance")
}

.selection_z_density <- function(a, rows, z, side, control) {
  if (is.null(control)) control <- a$selection$control
  draws <- a$draws[rows,,drop=FALSE]
  mu <- BayesTools::bt_contributions(a$model,draws) %*% t(a$design$matrix)
  loc <- .bias_shift(a,draws,mu)
  frame <- .selection_frame(a, draws, mu, .study_scales(a, draws), skip_reconstruction = TRUE)
  out <- matrix(0, length(rows), length(z))
  for (i in seq_along(rows)) {
    s <- a$selection
    partitions <- s$partition
    if (s$best[draws[i,"bias_indicator"]]) {
      # Integrated covariance never links distinct best-result events.
      # Conditional on retained error their normalized laws factor, so all
      # unrelated events cancel. Retain the complete marginal covariance
      # of the requested publication, including known sampling error.
      partitions <- split(seq_along(a$y), s$publication_groups)
    } else {
      # For a product event only integrated covariance connects the
      # factors inside a normalizer. Crossed retained errors can be
      # marginalized separately for each connected component.
      groups <- lapply(partitions, function(part) {
        I <- .covariance_slice(frame$cov, i, part)
        lapply(.dependency_blocks(I), function(index) part[index])
      })
      partitions <- do.call(c, groups)
    }
    for (part in partitions) {
      H <- .covariance_slice(frame$retained_cov, i, part)
      if (a$selection$sampling) H <- H + a$selection$known[part,part,drop=FALSE]
      I <- .covariance_slice(frame$cov, i, part)
      args <- .selection_args(a, draws, i, part, loc[i,part], I)
      # The publication law cancels for ordinary rows and for complete
      # conditioning with positive weights. Integrate their Gaussian marginal
      # directly, preserving the unconditional variance of every coordinate.
      if (all(args[[5L]] == 1) || all(diag(I)[args[[7L]] != 0] == 0)) {
        sd <- sqrt(diag(H) + diag(I))
        for (j in seq_along(part)) {
          se <- args[[3L]][j]
          out[i,] <- out[i,] + se * stats::dnorm(se * z, args[[1L]][j], sd[j])
        }
        next
      }
      args[[8L]][3:7] <- c(control$points_per_scramble, control$max_points_per_scramble,
                           control$scrambles, control$relative_tolerance, control$seed)
      projected <- tryCatch(.Call(C_rm_projection, args, H, as.numeric(z), as.integer(side)),
        error = function(e) stop(errorCondition(conditionMessage(e),
          class = c("RoBMA_selection_integration_error", "RoBMA_numerical_unavailable"), call = NULL)))
      if (is.null(projected)) {
        projected <- numeric(length(z))
        for (j in seq_along(part)) {
          projected <- projected + .project_event(args, H, I, j, z, side, control)
        }
      }
      out[i,] <- out[i,] + projected
    }
  }
  out / length(a$y)
}
