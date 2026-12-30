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
.cluster_log_average <- function(dimension, evaluate, control, design, hermite = TRUE) {
  average <- function(x) max(x) + log(sum(exp(x - max(x))))
  if (dimension == 0L) return(evaluate(matrix(numeric(), 1L, 0L)))
  previous <- NULL
  if (hermite && dimension <= 2L) {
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
    checked <- hermite || !is.null(previous) || points == control$max_points_per_scramble
    if (checked && is.finite(value) && is.finite(error) && error <= control$relative_tolerance) return(value)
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

# The observed numerator is the Gaussian log density plus the log
# publication weight. Exempt rows have region zero. For a partial best
# event the arguments already encode the cap from retained siblings.
.cluster_observed_kernel <- function(y, mu, covariance, args) {
  U <- tryCatch(chol(covariance), error = function(e) {
    .cluster_selection_error("The deleted cluster has no nonsingular Gaussian density.")
  })
  z <- backsolve(U, y - mu, transpose = TRUE)
  density <- sum(stats::dnorm(z, log = TRUE) - log(diag(U)))
  bins <- args[[7L]]
  eligible <- which(bins > 0)
  if (!length(eligible)) return(density)
  rule <- args[[8L]][2L]
  if (rule != 0) {
    ranks <- args[[6L]][bins[eligible]]
    groups <- if (rule == 1) list(seq_along(eligible)) else
      split(seq_along(eligible), args[[8L]][7L + eligible])
    winner <- vapply(groups, function(j) j[which.min(ranks[j])], 1L)
    eligible <- eligible[winner]
  }
  density + sum(log(args[[5L]][bins[eligible]]))
}

# Standard Normal integration coordinates shared by estimate and cluster
# deletion. Include can add the evaluation threshold of a CDF.
.selection_knots <- function(centers, width, include = numeric()) {
  transitions <- outer(centers[is.finite(centers)], c(-8, -3, 0, 3, 8) * width, "+")
  sort(unique(c(-Inf, -8, -4, 0, 4, 8, Inf, transitions, include[is.finite(include)])))
}

# In a best event crossing cluster boundaries, the prior error can put
# very little mass above a publication threshold. The integrand can still
# change substantially there. Mark each transition and its Gaussian width
# before integrating the full real line, including both tails.
.cluster_scalar_denominator <- function(log_ratio, location, se, variance, cuts, control) {
  knots <- .selection_knots(cuts - location/se, sqrt(variance)/se)
  integrand <- function(z) exp(log_ratio(cbind(z)) + stats::dnorm(z, log = TRUE))
  value <- error <- 0
  for (j in seq_len(length(knots) - 1L)) {
    part <- tryCatch(stats::integrate(integrand, knots[j], knots[j+1L],
                                      rel.tol = min(1e-7, control$relative_tolerance), abs.tol = 1e-14),
      error = function(e) .cluster_selection_error(paste("Cluster publication integral failed.", conditionMessage(e))))
    value <- value + part$value
    error <- error + part$abs.error
  }
  if (!is.finite(value) || value <= 0 || !is.finite(error) || error > control$relative_tolerance*value) {
    .cluster_selection_error("The cluster publication integral could not be resolved.")
  }
  log(value)
}

# Use a product rule for pairs when it fits the budget. The transition
# intervals are in prior probability units, so constant factors integrate
# exactly even when nearly the entire mass lies below one cut.
.cluster_prior_average <- function(log_ratio, location, se, variance, cuts, control, design) {
  dimension <- length(se)
  grid <- lapply(seq_along(se), function(j) {
    transitions <- .selection_knots(cuts - location[j]/se[j], sqrt(variance[j])/se[j])
    unique(stats::pnorm(transitions))
  })
  if (dimension == 2L) {
    previous <- NULL
    for (order in c(3L, 5L, 7L)) {
      if (prod(lengths(grid)-1) * order^2 > control$max_points_per_scramble) break
      rule <- .midpoint_rule(order)
      samples <- lapply(grid, function(p) {
        width <- diff(p)
        lower <- p[-length(p)] + outer(width, rule$probability)
        upper <- 1 - p[-1L] + outer(width, 1-rule$probability)
        z <- stats::qnorm(pmin(lower, upper))
        z[lower > .5] <- -z[lower > .5]
        list(node = as.numeric(z), log_weight = log(as.numeric(outer(width, rule$weight))))
      })
      z <- as.matrix(expand.grid(samples[[1L]]$node, samples[[2L]]$node))
      if (any(!is.finite(z))) break
      log_weight <- as.numeric(outer(samples[[1L]]$log_weight, samples[[2L]]$log_weight, "+"))
      values <- log_ratio(z) + log_weight
      value <- max(values) + log(sum(exp(values - max(values))))
      if (!is.null(previous) && is.finite(value) &&
          abs(value-previous) <= min(1e-5, control$relative_tolerance)) return(value)
      previous <- value
    }
  }

  # Give every transition interval part of the Halton budget. The
  # piecewise-linear map of probabilities has a known Jacobian.
  share <- min(.5, 1 / dimension)
  knots <- lapply(grid, function(probability) {
    proposal <- (1-share) * probability + share * seq(0, 1, length.out = length(probability))
    list(probability = probability, proposal = proposal, slope = diff(probability)/diff(proposal))
  })
  weighted <- function(z) {
    adjustment <- numeric(nrow(z))
    for (j in seq_len(ncol(z))) {
      rule <- knots[[j]]
      u <- stats::pnorm(z[, j])
      interval <- findInterval(u, rule$proposal, rightmost.closed = TRUE)
      slope <- rule$slope[interval]
      p <- rule$probability[interval] + slope * (u - rule$proposal[interval])
      right <- p > .5
      q <- (1-rule$probability[interval+1L]) + slope * (rule$proposal[interval+1L] - u)
      # On either outer interval the appropriate tail probability is
      # multiplied by the slope. Retain the original Gaussian log tail
      # even when pnorm has rounded u to zero or one.
      first <- !right & interval == 1L
      last <- right & interval == length(rule$slope)
      log_tail <- log(ifelse(right, q, p))
      log_tail[first] <- log(slope[first]) + stats::pnorm(z[first, j], log.p = TRUE)
      log_tail[last] <- log(slope[last]) + stats::pnorm(z[last, j], lower.tail = FALSE, log.p = TRUE)
      z[, j] <- ifelse(right, -1, 1) * stats::qnorm(log_tail, log.p = TRUE)
      adjustment <- adjustment + log(slope)
    }
    if (any(!is.finite(z))) .cluster_selection_error("Unresolved cluster probability node.")
    log_ratio(z) + adjustment
  }
  .cluster_log_average(dimension, weighted, control, design, hermite = FALSE)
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
  G <- .covariance_slice(frame$G, i, rows)
  mu <- frame$mean[i, rows]
  total <- .covariance_slice(frame$total, i, rows)
  base <- .cluster_event_args(a, i, rows, outside, mu, total)
  y <- a$y[rows]
  if (all(G == 0) || a$bias$kind[member] != "selection" || all(a$bias$exempt[rows])) {
    base[[5L]][] <- 1
    return(.cluster_observed_kernel(y, mu, total, base))
  }
  log_kernel <- .cluster_observed_kernel(y, mu, total, base)
  full <- .selection_args(a, a$draws, i, event, frame$location[i,event], .covariance_slice(frame$G, i, event))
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
  if (length(outside) && any(!a$bias$exempt[outside])) {
    base[[2L]] <- as.numeric(G)
    log_ratio <- function(z) {
      vapply(seq_len(nrow(z)), function(j) {
        base[[1L]] <- mu + se * z[j, ]
        .selection_native(y, base) - normalizer(base[[1L]])
      }, 0)
    }
    denominator <- if (length(rows) == 1L) {
      .cluster_scalar_denominator(log_ratio, mu, se, G[1,1], a$bias$sign * a$bias$z, s$control)
    } else {
      .cluster_prior_average(log_ratio, mu, se, diag(G), a$bias$sign * a$bias$z, s$control, design)
    }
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
  power <- .case_power(a)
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
                                     .covariance_slice(frame$cov, i, rows))
          .selection_native(a$y[rows], args, FALSE)
        }
        if (!is.finite(score)) .cluster_selection_error("A cluster selection score is not finite.")
        out[i,g] <- out[i,g] + power[event[1L]] * score
      }
    }
  }
  out
}