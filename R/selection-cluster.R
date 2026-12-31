# Specialized cluster deletion. Random effects declared as conditions
# stay fixed. Only the deleted rows' realized sampling errors are removed.
.cluster_selection_error <- function(message) {
  stop(errorCondition(message, class = c("RoBMA_cluster_integration_error",
    "RoBMA_selection_integration_error", "RoBMA_numerical_unavailable"), call = NULL))
}

# A best-rule event may straddle clusters. The best observed rank in
# the retained part caps the rank obtainable by the deleted part.
# See `.selection_cluster_score()` for the model and derivation.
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
# See `.cluster_sampling_score()` for the model and derivation.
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
# See `.cluster_sampling_score()` for the model and derivation.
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
# See `.cluster_sampling_score()` for the model and derivation.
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
# See `.cluster_sampling_score()` for the model and derivation.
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
# See `.cluster_sampling_score()` for the model and derivation.
.selection_knots <- function(centers, width, include = numeric()) {
  transitions <- outer(centers[is.finite(centers)], c(-8, -3, 0, 3, 8) * width, "+")
  sort(unique(c(-Inf, -8, -4, 0, 4, 8, Inf, transitions, include[is.finite(include)])))
}

# In a best event crossing cluster boundaries, the prior error can put
# very little mass above a publication threshold. The integrand can still
# change substantially there. Mark each transition and its Gaussian width
# before integrating the full real line, including both tails.
# See `.cluster_sampling_score()` for the model and derivation.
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
# See `.cluster_sampling_score()` for the model and derivation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Deleting sampling errors from a publication event
#'
#' Computes one event contribution to `.selection_cluster_score()`.
#'
#' @section Model and estimand of a sampling-conditioned cluster contribution:
#' Fix the declared random context and retained outcomes and errors. On the
#' deleted rows write \eqn{Y=\mu+e+u}, where \eqn{e\sim N(0,S^2)} and
#' \eqn{u\sim N(0,G)} are independent and \eqn{S=\mathrm{diag}(\mathrm{se})}.
#' Integrated effects in different clusters are independent. At fixed errors
#' tilt the full Gaussian event by \eqn{W/A(e)}, where \eqn{A(e)} averages
#' the reporting weight over all integrated effects, including those outside
#' the cluster. Write \eqn{w(y)} for the weight with outside outcomes fixed
#' and constant factors removed. The target is the joint log density of
#' the deleted outcomes under this event, integrating their errors.
#'
#' @section Derivation:
#' 1. Given the deleted errors the remaining kernel is
#'    \eqn{w(y)dP_{\mu+e+u}(y)/A(e)}. Its mass is \eqn{B(e)/A(e)} with
#'    \eqn{B(e)=E_u w(\mu+e+u)}. Integrating the numerator by conditioning
#'    the Gaussian base on \eqn{Y=y} gives, with \eqn{M=S^2+G},
#'    \deqn{\ell=\log\phi_M(y-\mu)+\log w(y)+\log E[1/A(e)|Y=y]-\log E_e[B(e)/A(e)].}
#'    These terms give `log_kernel`, `numerator` and the subtracted `denominator`.
#'    For a whole event \eqn{B=A}. For a partial best event only \eqn{B}
#'    uses the observed outside rank cap.
#' 2. `.cluster_observed_kernel()` uses \eqn{M=U^\top U} and solves
#'    \eqn{U^\top z=y-\mu}. For \eqn{k} rows the log density including
#'    the change of variables is
#'    \deqn{-\tfrac12[k\log(2\pi)+z^\top z]-\sum_j\log U_{jj}.}
#'    Add log weights of eligible bins, taking only the lowest rank per
#'    publication for best selection.
#' 3. For `.cluster_error_law()` diagonalize
#'    \eqn{S^{-1}GS^{-1}=Q\Lambda Q^\top}. Each rotated standardized
#'    residual is the sum of independent normals of variances 1 and
#'    \eqn{\lambda_j}. Regression of the error on this sum has slope
#'    \eqn{1/(1+\lambda_j)} and residual variance
#'    \eqn{f_j=\lambda_j/(1+\lambda_j)}. With \eqn{F=\mathrm{diag}(f)}
#'    and standard normal \eqn{Z}, `location` plus `loading` times \eqn{Z} is
#'    \deqn{(\mu+e)\mid y\ \sim\ y-SQFQ^\top S^{-1}(y-\mu)+SQF^{1/2}Z.}
#'    Omit zero columns. Average the reciprocal full mass at these locations.
#' 4. For the denominator use fresh errors \eqn{e=SZ}. Split at and around
#'    each threshold in standard error units. Integrate the scalar ratio
#'    against \eqn{\phi}. For pairs use product quadrature in probabilities
#'    \eqn{p=\Phi(z)} so \eqn{dp=\phi(z)dz}.
#' 5. `.cluster_log_average()` sums positive terms on a common log scale.
#'    It can use Hermite rules in low dimension or shifted Halton uniforms
#'    mapped through \eqn{\Phi^{-1}}. For the latter in `.cluster_prior_average()`,
#'    map each proposal interval linearly onto its probability interval.
#'    The log Jacobian `adjustment` is \eqn{\sum_j\log(\Delta p_j/\Delta u_j)}.
#'    Check variation across shifts and, when available, successive estimates.
#'
#' @section What must not change:
#' Use distinct error laws for numerator and denominator. Keep exempt rows
#' in the Gaussian density. An observed winner outside the cluster does
#' not fix a winner in the full normalizer.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/selection-conditioning.wl`, `tests/testthat/test-cluster.R` and `tests/testthat/test-maths-reconstruction.R`.
#'
#' @param a,frame Analysis and reconstructed source frame.
#' @param i Draw index.
#' @param event,rows Full event and its deleted rows.
#' @param design Reusable integration nodes.
#' @return One normalized log score.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint deletion of a selected cluster
#'
#' Provides cluster columns of `log_lik.brma()` for the specialized cluster model.
#'
#' @section Model and estimand of selected cluster scores:
#' For a cluster \eqn{g}, the target at a draw is
#' \eqn{\log p(y_g|y_{-g},\text{retained context})}. Conditional random
#' effects shift the mean. Integrated within and shared effects contribute
#' their respective terms to the Gaussian covariance:
#' \deqn{G_{ij}=\tau_i\tau_j[(1-\rho)1_{i=j}+\rho 1_{g_i=g_j}].}
#' Include only integrated terms. Each Gaussian publication block is
#' weighted by the product of eligible weights or by the weight at the
#' smallest eligible p-value per publication, and divided by its expected
#' weight. With conditioned sampling, remove the errors in the deleted cluster.
#'
#' @section Derivation:
#' 1. Split each independent event block into deleted `rows` and `outside`.
#'    With sampling integrated, Gaussian blocks in different clusters are
#'    independent given the context. Retained product weights cancel. For
#'    best selection `.cluster_event_args()` caps each candidate rank at the
#'    best eligible observed rank outside. For resulting weight \eqn{w},
#'    `.selection_native()` contributes
#'    \deqn{\log\phi_{G+S^2}(y-\mu)+\log w(y)-\log E[w(Y)],}
#'    where \eqn{S} is diagonal with the deleted SEs and the expectation
#'    uses the deleted Gaussian base. Independent scalar scores from
#'    `.normal_log_rows()` can be summed directly.
#' 2. With sampling conditioned, classify each draw before splitting events.
#'    If selection is inactive, all bin weights agree or all eligible
#'    integrated variances vanish, `.cluster_terms()` integrates both random
#'    effects, including those the help says to hold fixed. Otherwise
#'    `.cluster_sampling_score()` retains the declared random context.
#' 3. Independence makes joint log scores additive. Multiply each event
#'    contribution by its case power where admitted (independent singletons).
#'    If the draws contain the estimate-level effects, this power is one, and
#'    `.selection_repetitions()` adds \eqn{(w_i-1)\log L_i} for each estimate of the cluster.
#'
#' @section What must not change:
#' Delete the whole cluster jointly. Preserve the outside publication event,
#' the distinction between retained and integrated effects, and the separate
#' ordinary cluster route. A sum of estimate deletion scores generally differs.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-cluster.R`.
#'
#' @param a Prepared clustered analysis.
#' @return A matrix of joint log scores by draw and cluster.
#' @noRd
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
  power <- .selection_power(a)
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
  others <- .selection_repetitions(a, a$draws, frame, tau)
  if (!is.null(others)) out <- out + t(rowsum(t(others), a$cluster, reorder = FALSE))
  out
}