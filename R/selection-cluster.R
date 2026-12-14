# Specialized cluster deletion. Random effects declared as conditions
# stay fixed. Only the deleted rows' realized sampling errors are removed.
.cluster_selection_error <- function(message) {
  stop(errorCondition(message, class = c("RoBMA_cluster_integration_error",
    "RoBMA_selection_integration_error", "RoBMA_numerical_unavailable"), call = NULL))
}

# A best-rule event may straddle clusters. The best observed rank in
# the retained part caps the rank obtainable by the deleted part.
.cluster_event_args <- function(a, i, rows, outside, location, covariance) {
  args <- .selection_args(a, a$draws, i, rows, location, covariance)
  retained <- outside[!a$bias$exempt[outside]]
  if (length(retained) && args[[8L]][2L] == 1) {
    ranks <- args[[6L]]
    cap <- min(ranks[a$bias$region[retained]])
    args[[5L]] <- args[[5L]][match(pmin(ranks, cap), ranks)]
  }
  args
}

# One local design per dimension and budget. Independent shifts of
# Halton points give replicate estimates and preserve the caller's RNG.
.cluster_designs <- function(control) {
  cache <- new.env(parent = emptyenv())
  function(dimension, points) {
    id <- paste(dimension, points, sep = "/")
    if (!is.null(cache[[id]])) return(cache[[id]])
    previous <- get0(".Random.seed", .GlobalEnv, inherits = FALSE)
    kinds <- RNGkind()
    on.exit({
      do.call(RNGkind, as.list(kinds))
      if (is.null(previous)) rm(".Random.seed", envir = .GlobalEnv)
      else assign(".Random.seed", previous, .GlobalEnv)
    })
    set.seed(control$seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    shifts <- control$scrambles
    if (points * as.double(shifts) * dimension > .Machine$integer.max) {
      .cluster_selection_error("The requested selection integration design is too large.")
    }
    bases <- integer()
    candidate <- 2L
    while (length(bases) < dimension) {
      if (!any(candidate %% bases == 0)) bases <- c(bases, candidate)
      candidate <- candidate + 1L
    }
    design <- vapply(bases, function(base) {
      index <- seq_len(points)
      inverse <- numeric(points)
      scale <- 1
      while (any(index > 0)) {
        scale <- scale / base
        inverse <- inverse + (index %% base) * scale
        index <- index %/% base
      }
      stats::qnorm(as.numeric(outer(stats::runif(shifts), inverse, "+") %% 1))
    }, numeric(points * shifts))
    if (any(!is.finite(design))) .cluster_selection_error("A cluster integration node cannot be represented.")
    cache[[id]] <- design
    design
  }
}

# Each expectation is positive. Average on a common log scale, with a
# separate convergence check for each factor of a partial-event ratio.
.cluster_log_average <- function(dimension, evaluate, control, design) {
  average <- function(x) max(x) + log(sum(exp(x - max(x))))
  if (dimension == 0L) return(evaluate(matrix(numeric(), 1L, 0L)))
  previous <- NULL
  if (dimension <= 2L) {
    for (rule in .paired_rules) {
      if (nrow(rule)^dimension > control$max_points_per_scramble) break
      x <- rule[, 1L]
      logw <- rule[, 2L] + stats::dnorm(x, log = TRUE)
      nodes <- if (dimension == 1L) cbind(x) else as.matrix(expand.grid(x, x))
      if (dimension == 2L) logw <- as.numeric(outer(logw, logw, "+"))
      value <- average(evaluate(nodes) + logw)
      if (!is.null(previous) && is.finite(value) &&
          abs(value-previous) <= min(1e-6, control$relative_tolerance)) return(value)
      previous <- value
    }
  }
  previous <- NULL
  points <- control$points_per_scramble
  repeat {
    values <- evaluate(design(dimension, points))
    peak <- max(values)
    estimates <- rowMeans(matrix(exp(values - peak), control$scrambles, points))
    value <- peak + log(mean(estimates))
    error <- stats::sd(estimates) / (sqrt(control$scrambles) * mean(estimates))
    if (!is.null(previous)) error <- max(error, abs(expm1(value - previous)))
    if (is.finite(value) && is.finite(error) && error <= control$relative_tolerance) return(value)
    if (points >= control$max_points_per_scramble) {
      .cluster_selection_error(sprintf(paste0("Selection deletion had relative integration error %.4g. ",
        "Increase 'max_points_per_scramble' in 'selection_control' when fitting."), error))
    }
    previous <- value
    points <- min(2 * points, control$max_points_per_scramble)
  }
}

# V is diagonal for the cluster interface. In sampling-error units the
# conditional covariance of e | y is diagonal in the eigenbasis of G,
# with eigenvalues lambda/(1+lambda). Exact zero directions stay fixed.
.cluster_error_law <- function(y, mean, se, G) {
  decomposition <- eigen(G / tcrossprod(se), symmetric = TRUE)
  values <- decomposition$values
  tolerance <- max(values) * length(y) * .Machine$double.eps * 10
  if (any(values < -tolerance)) .cluster_selection_error("Invalid integrated selection covariance.")
  active <- values > tolerance
  basis <- decomposition$vectors[, active, drop = FALSE]
  fraction <- values[active] / (1 + values[active])
  correction <- basis %*% (fraction * crossprod(basis, (y - mean)/se))
  location <- y - se * drop(correction)
  loading <- se * sweep(basis, 2L, sqrt(fraction), "*")
  list(location = location, loading = loading)
}

# In a sampling-conditioned model the likelihood for the deleted
# observations is the marginal Gaussian density times their observed
# weight and E[1/A(e) | y]. For a partial publication event, normalize
# by E[A_deleted(e) / A(e)] over the deleted errors before observing y.
.cluster_sampling_score <- function(a, frame, i, event, rows, design) {
  s <- a$selection
  member <- a$draws[i, "bias_indicator"]
  if (!s$best[member]) event <- rows
  outside <- setdiff(event, rows)
  G <- frame$G[[i]][rows, rows, drop = FALSE]
  mu <- frame$mean[i, rows]
  base <- .cluster_event_args(a, i, rows, outside, mu, frame$total[[i]][rows,rows,drop = FALSE])
  y <- a$y[rows]
  if (all(G == 0) || a$bias$kind[member] != "selection" || all(a$bias$exempt[rows])) {
    base[[5L]][] <- 1
    return(.selection_native(y, base, FALSE))
  }
  # The observed weight is known exactly. Recover log Gaussian plus log
  # weight using the same capped event for the density and normalizer.
  log_kernel <- .selection_native(y, base, FALSE) + .selection_native(y, base)
  full <- .selection_args(a, a$draws, i, event, frame$location[i,event], frame$G[[i]][event,event,drop=FALSE])
  at <- match(rows, event)
  normalizer <- function(location) {
    full[[1L]][at] <- location
    .selection_native(a$y[event], full)
  }
  se <- a$se[rows]
  law <- .cluster_error_law(y, mu, se, G)
  numerator <- .cluster_log_average(ncol(law$loading), function(z) {
    locations <- sweep(tcrossprod(z, law$loading), 2L, law$location, "+")
    -vapply(seq_len(nrow(z)), function(j) normalizer(locations[j, ]), 0)
  }, s$control, design)
  denominator <- 0
  if (length(outside)) {
    base[[2L]] <- as.numeric(G)
    denominator <- .cluster_log_average(length(rows), function(z) {
      vapply(seq_len(nrow(z)), function(j) {
        base[[1L]] <- mu + se * z[j, ]
        .selection_native(y, base) - normalizer(base[[1L]])
      }, 0)
    }, s$control, design)
  }
  log_kernel + numerator - denominator
}

.selection_cluster_score <- function(a) {
  if (!a$multilevel || !is.null(a$mv) || !.selected(a)) .unsupported("Cluster selection for this model")
  clusters <- unname(split(seq_along(a$cluster), a$cluster))
  mu <- .location(a)
  tau <- .tau_draws(a)
  if (is.null(a$selection)) {
    rows <- .normal_log_rows(a, a$draws, mu, tau)
    return(t(rowsum(t(rows), a$cluster)))
  }
  s <- a$selection
  design <- .cluster_designs(s$control)
  frame <- .selection_frame(a, a$draws, mu, tau)
  out <- matrix(0, nrow(a$draws), length(clusters))
  use <- seq_len(nrow(out))
  if (s$sampling) {
    # With no variable publication tilt the ordinary Gaussian deletion
    # law integrates every random source and sampling error.
    weights <- a$draws[, sprintf("omega[%d]", seq_len(ncol(s$ranks))), drop = FALSE]
    ordinary <- a$bias$kind[a$draws[, "bias_indicator"]] != "selection" |
      apply(weights, 1L, function(w) all(w == w[1L])) |
      vapply(seq_len(nrow(a$draws)), function(i) all(diag(frame$G[[i]])[!a$bias$exempt] == 0), logical(1))
    if (any(ordinary)) out[ordinary, ] <- .cluster_terms(a, "cluster", TRUE,
      a$draws[ordinary, , drop = FALSE])
    use <- use[!ordinary]
  }
  for (event in s$partition) {
    for (g in unique(a$cluster[event])) {
      rows <- intersect(event, clusters[[g]])
      outside <- setdiff(event, rows)
      for (i in use) {
        score <- if (s$sampling) {
          .cluster_sampling_score(a, frame, i, event, rows, design)
        } else {
          args <- .cluster_event_args(a, i, rows, outside, frame$location[i,rows],
                                     frame$cov[[i]][rows,rows,drop=FALSE])
          .selection_native(a$y[rows], args, FALSE)
        }
        if (!is.finite(score)) .cluster_selection_error("A cluster selection score is not finite.")
        out[i,g] <- out[i,g] + score
      }
    }
  }
  out
}
