# When V is integrated, the joint selection normalizer cancels in
# estimate deletion. The other observed outcomes determine the Schur
# law and (only under best selection) cap the deleted outcome's rank.
# See `.selection_deletion()` for the model and derivation.
.conditional_weights <- function(a, draws, i) {
  s <- a$selection
  b <- a$bias
  omega <- draws[, sprintf("omega[%d]", seq_len(ncol(s$ranks))), drop = FALSE]
  if (b$exempt[i]) return(matrix(1, nrow(omega), ncol(omega)))
  for (j in which(s$best)) {
    use <- which(draws[, "bias_indicator"] == j)
    siblings <- which(s$publication_groups == s$publication_groups[i] & !b$exempt)
    siblings <- setdiff(siblings, i)
    if (!length(siblings) || !length(use)) next
    ranks <- s$ranks[j, ]
    cap <- min(ranks[b$region[siblings]])
    omega[use, ] <- omega[use, match(pmin(ranks, cap), ranks), drop = FALSE]
  }
  omega
}

# See `.selection_deletion()` for the model and derivation.
.selection_conditional <- function(a, source) {
  n <- nrow(a$draws)
  mu <- source$location
  if (inherits(source$cov, "selection_covariances")) {
    sc <- source$cov
    storage.mode(mu) <- "double"
    w_mat <- sc$weights
    storage.mode(w_mat) <- "double"
    fixed <- sc$fixed
    storage.mode(fixed) <- "double"
    kernels <- lapply(sc$kernels, function(km) { if (!is.double(km)) storage.mode(km) <- "double"; km })
    roots <- lapply(sc$roots, function(rm) { if (!is.double(rm)) storage.mode(rm) <- "double"; rm })
    part <- lapply(a$selection$partition, as.integer)
    res_cpp <- .Call(
      C_rm_mv_terms,
      as.double(a$y), mu, fixed, kernels, w_mat, roots, as.integer(sc$index), part, 2L
    )
    if (is.list(res_cpp) && !is.null(res_cpp$error)) {
      .precision_unavailable(res_cpp$draw, res_cpp$value)
    }
    return(list(
      mean = res_cpp$mean,
      variance = res_cpp$variance,
      conditional_weights = lapply(seq_along(a$y), function(i) .conditional_weights(a, a$draws, i))
    ))
  }
  variance <- matrix(0, n, length(a$y))
  for (rows in a$selection$partition) {
    for (i in seq_len(n)) {
      M <- .covariance_slice(source$cov, i, rows)
      Q <- .precision(M, i)
      variance[i,rows] <- 1 / diag(Q)
      mu[i,rows] <- a$y[rows] - drop(Q %*% (a$y[rows] - mu[i,rows])) * variance[i,rows]
    }
  }
  list(mean = mu, variance = variance,
       conditional_weights = lapply(seq_along(a$y), function(i) .conditional_weights(a, a$draws, i)))
}

# Pseudoinverse of the retained subspace only. A deterministic coordinate
# retains its point mass. Singular components never acquire extra noise.
# See `.sampling_deletion()` for the model and derivation.
.condition_one <- function(K, r, j) {
  part <- .regression(K, j)
  c(sum(part$coefficient * r[-j]), part$variance)
}

# Regression of the rows j on the others
# See `.sampling_deletion()` for the model and derivation.
.regression <- function(K, j) {
  if (nrow(K) == length(j) || all(K[j,-j] == 0)) return(list(coefficient = matrix(0, length(j), nrow(K) - length(j)), variance = K[j,j,drop = FALSE]))
  E <- eigen(K[-j,-j,drop = FALSE], symmetric = TRUE)
  keep <- E$values > max(E$values) * nrow(K) * .Machine$double.eps * 10
  Q <- E$vectors[,keep,drop = FALSE]
  coef <- (K[j,-j,drop = FALSE] %*% Q) %*% (t(Q) / E$values[keep])
  v <- K[j,j,drop = FALSE] - coef %*% K[-j,j,drop = FALSE]
  v <- (v + t(v)) / 2
  zero <- abs(diag(v)) <= diag(K)[j] * 64 * nrow(K) * .Machine$double.eps
  v[zero,] <- v[,zero] <- 0
  if (any(diag(v) < 0)) .invalid("Negative conditional variance on the retained subspace.")
  list(coefficient = coef, variance = v)
}

# Add interval masses in log space. A zero-weight bin contributes -Inf.
# See `.sampling_deletion()` for the model and derivation.
.log_pair_sum <- function(x, y) {
  largest <- pmax(x, y)
  keep <- is.finite(largest)
  largest[keep] <- largest[keep] + log1p(exp(-abs(x[keep] - y[keep])))
  largest
}

# One signed Gaussian row, possibly evaluated at several error offsets.
# Normalize on its standard Normal scale before translating the mean.
# Neither the upper tail nor the variance is a subtraction on the raw
# outcome scale.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Mass, moments and tails of a weighted normal row
#'
#' Used by `.selected_moments()` and `.sampling_deletion()` for a signed outcome or offset.
#'
#' @section Model and estimand of a selection step:
#' Let \eqn{X=\mu+\sigma U} with \eqn{U} standard normal and step function
#' \eqn{w(X)=w_j} between descending edges \eqn{c_j,c_{j+1}}. The target law is
#' \deqn{P_w(dx)=w(x)P_X(dx)/A,\qquad A=E[w(X)].}
#' Return its mean and variance, log mass \eqn{\log A} and, at a requested
#' limit, the log masses on each side before division by \eqn{A}.
#'
#' @section Derivation:
#' 1. Standardize the edges to \eqn{a_j=(c_j-\mu)/\sigma}. The density factor
#'    \eqn{1/\sigma} cancels the Jacobian. With standard normal CDF and density
#'    \eqn{\Phi,\phi}, `rm_selection_step()` sums in log space:
#'    \deqn{A=\sum_j w_j[\Phi(a_j)-\Phi(a_{j+1})].}
#'    Split the interval containing `limit` to get `lower` and `upper`.
#' 2. Integrate \eqn{u\phi=-\phi'} and \eqn{u^2\phi=\phi-(u\phi)'}.
#'    Interior endpoints combine with differences of adjacent weights:
#'    \deqn{d_j=(w_j-w_{j+1})\phi(a_{j+1})/A,\quad F=\sum_j d_j,\quad S=\sum_j a_{j+1}d_j.}
#'    Thus `first` is \eqn{E_w U=F} and `second` is \eqn{E_w U^2-1=S}.
#'    Return \eqn{\mu+\sigma F} and \eqn{\sigma^2(1+S-F^2)}.
#' 3. At zero SD take the weight at `mu` directly, putting equality in the
#'    higher interval. The whole atom belongs to the lower tail if it equals `limit`.
#'
#' @section What must not change:
#' Keep unnormalized tail masses. `.selected_moments()` restores the original
#' direction and skips exempt rows and frames already integrated over errors.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-influence.R`, `tests/testthat/test-maths-reconstruction.R`.
#'
#' @param mu,sd Normal means and standard deviations.
#' @param edges,w Descending endpoints and weights in that order.
#' @param limit Optional split point.
#' @param mass_only Return just the log mass.
#' @return Log masses and normalized moments, or the log mass alone.
#' @noRd
.selection_step <- function(mu, sd, edges, w, limit = NULL, mass_only = FALSE) {
  n <- length(mu)
  bins <- length(edges) - 1L
  if (!is.matrix(w)) w <- matrix(w, n, bins, byrow = TRUE)
  if (length(sd) == 1L && sd == 0) {
    index <- 1L + vapply(mu, function(x) sum(x < edges[-c(1L, length(edges))]), integer(1L))
    mass <- log(w[cbind(seq_len(n), index)])
    if (mass_only) return(mass)
    return(list(log_mass = mass, mean = mu, variance = numeric(n),
                lower = ifelse(mu <= limit, mass, -Inf), upper = ifelse(mu > limit, mass, -Inf)))
  }
  step <- .Call(C_rm_selection_step, as.double(mu), as.double(sd), as.double(edges), w + 0,
                if (!is.null(limit)) as.double(limit), mass_only)
  if (mass_only) return(step[, 1L])
  if (any(!is.finite(step[, 1L]))) .unsupported("A selection normalizer outside numeric range")
  list(log_mass = step[, 1L], mean = step[, 2L], variance = step[, 3L],
       lower = step[, 4L], upper = step[, 5L])
}

# See `.selection_step()` for the model and derivation.
.selected_moments <- function(a, frame) {
  if (isTRUE(frame$integrated)) return(frame)
  sign <- a$bias$sign
  for (j in seq_along(a$y)) {
    if (a$bias$exempt[j]) next
    w <- frame$conditional_weights[[j]]
    if (is.null(w)) w <- a$draws[, sprintf("omega[%d]", seq_len(length(a$bias$z)-1L)), drop = FALSE]
    step <- .selection_step(sign * frame$mean[, j], sqrt(frame$variance[, j]), a$se[j] * a$bias$z, w)
    frame$mean[, j] <- sign * step$mean
    frame$variance[, j] <- step$variance
  }
  if (any(!is.finite(frame$variance) | frame$variance <= 0)) .unsupported("Unresolved selected moments")
  frame
}

# Normalize each adaptive subintegral locally, including the Gaussian
# factor. If a later node reveals a much larger peak, restart that piece
# so every evaluation contributing to its integral uses the same scale.
# See `.sampling_deletion()` for the model and derivation.
.selection_log_piece <- function(log_density, left, right, reference) {
  peak <- reference
  scaled <- function(x) {
    value <- log_density(x)
    largest <- max(value)
    if (is.na(largest) || largest == Inf) .unsupported("A nonfinite selection integrand")
    if (largest == -Inf) return(numeric(length(x)))
    if (peak == -Inf) peak <<- largest
    if (largest - peak > 64) {
      peak <<- largest
      stop(errorCondition("A higher local integration scale is needed.",
                          class = "RoBMA_rescale_integral", call = NULL))
    }
    exp(value - peak)
  }
  repeat {
    part <- tryCatch(stats::integrate(scaled, left, right, rel.tol = 1e-7,
                                      abs.tol = 1e-12, stop.on.error = FALSE),
                     RoBMA_rescale_integral = function(e) NULL)
    if (!is.null(part)) break
  }
  if (part$message != "OK" || !is.finite(part$value) || part$value < 0) {
    .unsupported("An unresolved selection integral on a transition interval")
  }
  peak + log(part$value)
}

# Work in offsets from the ordinary conditional mean. The density uses
# the conditional error given the candidate outcome. The moments and CDF
# use its distribution given the other observed errors. In both integrals
# the reciprocal publication probability is a log weight.
# See `.sampling_deletion()` for the model and derivation.
.selection_error_integral <- function(z, error_var, effect_var, edges, weight, log_normalizer,
                                      score_only = FALSE, normalizer_edges = edges,
                                      normalizer_sd = sqrt(effect_var)) {
  total <- error_var + effect_var
  noise <- sqrt(error_var)
  spread <- sqrt(effect_var)
  given <- error_var / total * z
  scale <- sqrt(effect_var * (error_var / total))
  independent <- is.null(log_normalizer)
  if (independent) {
    log_normalizer <- function(t) .selection_step(t, spread, edges, weight, mass_only = TRUE)
  }
  result <- function(density, mean = NA_real_, variance = NA_real_, lower = NA_real_, upper = NA_real_) {
    c(density, mean, variance, lower, upper)
  }
  if (noise == 0) {
    p <- .selection_step(0, spread, edges, weight, z)
    return(result(-p$log_mass, p$mean, p$variance, p$lower - p$log_mass, p$upper - p$log_mass))
  }
  step_at <- function(t) {
    p <- .selection_step(t, spread, edges, weight, z)
    p$logZ <- if (independent) p$log_mass else log_normalizer(t)
    p
  }
  evaluate <- function(rule) {
    x <- rule[, 1L]
    log_q <- rule[, 2L] + stats::dnorm(x, log = TRUE)
    if (!score_only) {
      # A narrow conditional CDF can alias consecutive Hermite grids.
      # Require the same grid to recover the unweighted Gaussian tail,
      # whose convolution is known analytically.
      shift <- if (abs(z) > 4 * sqrt(total)) abs(given) / noise else 0
      tail <- stats::pnorm(noise*(x + shift) - abs(z), sd = spread, log.p = TRUE)
      check <- .log_total(log_q - shift*(x + shift/2) + tail)
      exact <- stats::pnorm(-abs(z), sd = sqrt(total), log.p = TRUE)
      if (!is.finite(check) || abs(check - exact) > 1e-6) return(result(NA_real_))
    }
    numerator <- .log_total(log_q - log_normalizer(given + scale*x))
    if (score_only && independent) return(result(numerator))
    step <- step_at(noise * x)
    log_mass <- log_q + step$log_mass - step$logZ
    denominator <- if (independent) 0 else .log_total(log_mass)
    if (score_only) return(result(numerator - denominator))
    prob <- exp(log_mass - denominator)
    center <- sum(step$mean * prob)
    variance <- sum((step$variance + (step$mean - center)^2) * prob)
    lower <- .log_total(log_q + step$lower - step$logZ)
    upper <- .log_total(log_q + step$upper - step$logZ)
    if (abs(z) > 4 * sqrt(total)) {
      # Far outliers can put the smaller tail beyond the central nodes.
      # Shift the Gaussian proposal to E[error | y] with the exact ratio.
      shift <- given / noise
      tail <- step_at(given + noise*x)
      weighted <- log_q - shift*(x + shift/2) - tail$logZ
      if (z < 0) lower <- .log_total(weighted + tail$lower)
      else upper <- .log_total(weighted + tail$upper)
    }
    result(numerator - denominator, center, variance, lower - denominator, upper - denominator)
  }
  # When a conditional transition is narrower than the central node
  # spacing of the finest rule, split around its actual width instead.
  spacing <- pi / sqrt(nrow(.paired_rules[[length(.paired_rules)]]))
  if (spread > 0 && (spread >= spacing * noise || (independent && score_only))) {
    last <- NULL
    for (rule in .paired_rules[-1L]) {
      next_value <- evaluate(rule)
      compare <- if (score_only) next_value[1L] else next_value
      if (!is.null(last) && all(is.finite(c(last, compare))) && max(abs(compare - last)) < 1e-5) {
        return(next_value)
      }
      last <- compare
    }
  }

  # Resolve narrow transitions between the observed value and every
  # publication cutoff. Include both unbounded tails.
  log_average <- function(location, sigma, log_value) {
    if (sigma == 0) return(log_value(location))
    knots <- .selection_knots((c(z, edges) - location)/sigma, spread/sigma)
    if (!independent && (normalizer_sd != spread || !identical(edges, normalizer_edges))) {
      # The event normalizer integrates the original latent law. Its
      # transitions can differ from the conditional row's Schur law.
      extra <- .selection_knots((normalizer_edges - location)/sigma, normalizer_sd/sigma)
      knots <- sort(unique(c(knots, extra)))
    }
    integrand <- function(x) stats::dnorm(x, log = TRUE) + log_value(location + sigma*x)
    # Start near the center of this Gaussian. Use accumulated mass
    # to scale the absolute tolerance on distant intervals, while
    # allowing any new dominant interval to choose its own higher peak.
    left <- knots[-length(knots)]
    right <- knots[-1L]
    log_mass <- -Inf
    for (j in order(pmin(abs(left), abs(right)))) {
      piece <- .selection_log_piece(integrand, left[j], right[j], log_mass)
      log_mass <- .log_pair_sum(log_mass, piece)
    }
    log_mass
  }
  numerator <- log_average(given, scale, function(t) -log_normalizer(t))
  denominator <- if (independent) 0 else log_average(0, noise, function(t) {
    p <- step_at(t)
    p$log_mass - p$logZ
  })
  if (score_only) return(result(numerator - denominator))
  # Integrate the positive and negative first moments separately. No
  # unnormalized probability or unnormalized moment needs to fit in a double.
  first <- function(sign) {
    value <- log_average(0, noise, function(t) {
      p <- step_at(t)
      log(pmax(0, sign*p$mean)) + p$log_mass - p$logZ
    })
    exp(value - denominator)
  }
  center <- first(1) - first(-1)
  log_variance <- log_average(0, noise, function(t) {
    p <- step_at(t)
    log(p$variance + (p$mean - center)^2) + p$log_mass - p$logZ
  })
  tail <- function(lower) {
    shift <- if (lower == (z < 0)) given else 0
    value <- log_average(shift, noise, function(t) {
      p <- step_at(t)
      correction <- -(shift / noise) * ((t - shift / 2) / noise)
      log_tail <- if (lower) p$lower else p$upper
      correction + log_tail - p$logZ
    })
    value - denominator
  }
  result(numerator - denominator, center, exp(log_variance - denominator), tail(TRUE), tail(FALSE))
}

# On deleting i, the previously stored e_i is removed with y_i. Integrate
# the *reciprocal* publication normalizer against the conditional error
# distribution in both the numerator and denominator of the score.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Estimate deletion with retained sampling errors
#'
#' Computes the density, tails and moments used by `.selection_deletion()`.
#'
#' @section Model and estimand of sampling-conditioned deletion:
#' At fixed parameters write \eqn{Y=m+e+u},
#' with independent Gaussian sources \eqn{e\sim N(0,V)}, \eqn{u\sim N(0,G)}. If publication is conditioned on effects
#' of single estimates, \eqn{e} includes them and \eqn{V} has their variance on its diagonal.
#' `.sampling_scores()` serves effects that estimates share.
#' Given \eqn{e}, multiply the law of \eqn{Y} by the publication weight
#' \eqn{W(Y)/A(e)}, where \eqn{A(e)=E_u W(m+e+u)}. For deleted row \eqn{i}
#' and remaining rows \eqn{R}, the target is the law of \eqn{Y_i} given
#' \eqn{Y_R=y_R,e_R}, including the original reporting event. Integrate out
#' both \eqn{e_i} and \eqn{u_i}.
#'
#' @section Derivation:
#' 1. Under the Gaussian base, the retained values of each source are known:
#'    `sampled_error` for errors and `residual` for integrated effects. For
#'    covariance \eqn{K} and values \eqn{r_R}, `.condition_one()` subtracts
#'    the linear projection. The residual is independent of the retained values:
#'    \deqn{b=K_{iR}K_{RR}^{+},\qquad h=b r_R,\qquad v=K_{ii}-bK_{Ri}.}
#'    Use the inverse on the positive eigenspace. Call these pairs `error`
#'    and `effect`. Set `origin` to \eqn{o=m_i+h_e+h_u}.
#' 2. For direction \eqn{s=\pm1}, set \eqn{T=s(e_i-h_e)} and
#'    \eqn{X=s(Y_i-o)}. Thus \eqn{T\sim N(0,a)}, \eqn{X|T=t\sim N(t,b)}
#'    with \eqn{a=v_e,b=v_u}. Write \eqn{w(x)} for the product factor or
#'    rank-capped best weight at \eqn{o+sx}. Retained factors constant in
#'    \eqn{x,t} cancel. With \eqn{A(t)} evaluated at \eqn{e_i=h_e+st},
#'    define \eqn{B(t)=E[w(X)|T=t]} under this base. The conditional joint law
#'    is the base law times \eqn{w(x)/[A(t)D]}, where
#'    \deqn{D=E_T[B(T)/A(T)].}
#'    `.selection_step()` gives \eqn{B}. `log_normalizer` uses the full
#'    integrated covariance and the original mean before conditioning on
#'    \eqn{u_R}. For an independent product factor we can take \eqn{A=B}.
#' 3. The density requires \eqn{a+b>0}. If both variances vanish,
#'    `.sampling_deletion()` raises `RoBMA_unavailable` before testing
#'    for cancellation. Completing the square gives
#'    \deqn{T|X=z\sim N(az/(a+b),ab/(a+b)),\qquad z=s(y_i-o).}
#'    The sign change has unit absolute Jacobian. With \eqn{\phi_v} the centered
#'    normal density of variance \eqn{v}, the log score is
#'    \deqn{\log\phi_{a+b}(z)+\log w(z)+\log E[1/A(T)|X=z]-\log D.}
#'    The last two terms are `out[1]` from `.selection_error_integral()`.
#'    If \eqn{a=0}, fix \eqn{T=0} and normalize the step law directly.
#'    If \eqn{b=0}, mix the point masses \eqn{X=T} over the error law.
#' 4. Mix the step means \eqn{m_t} and variances \eqn{v_t} with probability
#'    \eqn{dP_*(t)=B(t)dP_T(t)/(A(t)D)}. For \eqn{c=E_* m_T}, return
#'    \eqn{o+sc} and \eqn{E_*[v_T+(m_T-c)^2]}. Replace \eqn{B(t)} in
#'    \eqn{D} by either tail mass and divide by \eqn{D} for that probability.
#'    Swap tails for negative direction.
#' 5. Hermite nodes use log probability `log_q`. Adaptive integration splits
#'    at transitions and restores each local log scale. Shifting a standard
#'    normal node \eqn{x} by \eqn{d} for a rare tail adds the log density ratio
#'    \eqn{-d(x+d/2)}. If the tilt cancels, use the base law directly.
#'
#' @section What must not change:
#' Remove the deleted error even for constant weights. Preserve both retained
#' sources separately. The reciprocal is inside the expectation and the two
#' expectations use different error laws.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/selection-conditioning.wl`, `tests/testthat/test-maths-reconstruction.R` and `tests/testthat/test-cluster.R`.
#'
#' @param a,source Analysis and frame from `.selection_frame()`.
#' @param values Candidate values, one substitution at a time.
#' @param score_only Skip unneeded moments and tails.
#' @param sources Retained effects of single estimates from `.sampling_sources()`. They belong to the errors.
#' @return Per-draw log scores with optional predictive summaries by estimate.
#' @noRd
.sampling_deletion <- function(a, source, values = a$y, score_only = FALSE, sources = .sampling_sources(a, source)) {
  source$mean <- source$mean - sources$effect
  b <- a$bias
  s <- a$selection
  n <- nrow(a$draws)
  k <- length(a$y)
  log_score <- log_lower <- log_upper <- center <- variance <- matrix(0, n, k)
  weights <- a$draws[, sprintf("omega[%d]", seq_len(ncol(s$ranks))), drop = FALSE]
  ordinary <- vapply(seq_len(n), function(i) {
    all(diag(source$G[[i]])[!b$exempt] == 0) || all(weights[i, ] == weights[i, 1L])
  }, logical(1))
  # Estimate deletion retains the other realized errors and conditioned
  # random sources even on a branch where the selection tilt cancels.
  # Whole-cluster deletion has a different context.
  for (h in s$partition) for (j in seq_along(h)) {
    column <- h[j]
    capped <- .conditional_weights(a, a$draws, column)
    for (i in seq_len(n)) {
      e <- source$sampled_error[i,h]
      G <- .covariance_slice(source$G, i, h)
      error <- .condition_one(s$known[h,h,drop=FALSE], e, j) + c(0, sources$variance[i,column])
      residual <- a$y[h] - source$location[i,h]
      effect <- .condition_one(G, residual, j)
      m <- source$mean[i,column] + effect[1L]
      v <- error[2L] + effect[2L]
      if (v <= 0) .unsupported("A deterministic held-out outcome")
      y <- values[column]
      origin <- m + error[1L]
      delta <- (y - m) - error[1L]
      member <- a$draws[i, "bias_indicator"]
      if (ordinary[i] || all(G == 0) || b$exempt[column] || b$kind[member] != "selection") {
        center[i,column] <- origin
        variance[i,column] <- v
        log_score[i,column] <- stats::dnorm(delta, sd = sqrt(v), log = TRUE)
        log_lower[i,column] <- stats::pnorm(delta, sd = sqrt(v), log.p = TRUE)
        log_upper[i,column] <- stats::pnorm(-delta, sd = sqrt(v), log.p = TRUE)
        next
      }
      sign <- b$sign
      weight <- capped[i, ]
      edges <- (b$z * a$se[column] - sign*m) - sign*error[1L]
      bin <- .selection_regions(b, replace(a$y, column, y), a$se)[column]
      # For a product with independent integrated effects the factors
      # from other rows cancel. Otherwise retain the complete event.
      log_normalizer <- NULL
      if (any(G[j, -j] != 0) || s$best[member]) {
        args <- .selection_args(a, a$draws, i, h, source$location[i,h], G)
        log_normalizer <- function(offset) vapply(offset, function(t) {
          args[[1L]][j] <- source$mean[i,column] + error[1L] + sign*t
          .selection_native(a$y[h], args)
        }, numeric(1L))
      }
      out <- .selection_error_integral(sign*delta, error[2L], effect[2L], edges, weight,
                                       log_normalizer, score_only,
                                       normalizer_edges = edges + sign*effect[1L],
                                       normalizer_sd = sqrt(G[j, j]))
      if (!is.finite(out[1L]) || (!score_only && any(!is.finite(out)))) {
        .unsupported("Unresolved sampling-conditioned deletion integral")
      }
      log_score[i,column] <- stats::dnorm(delta, sd = sqrt(v), log = TRUE) + log(weight[bin]) + out[1L]
      center[i,column] <- origin + sign*out[2L]
      variance[i,column] <- out[3L]
      log_lower[i,column] <- if (sign == 1) out[4L] else out[5L]
      log_upper[i,column] <- if (sign == 1) out[5L] else out[4L]
    }
  }
  probability <- ifelse(log_lower <= log_upper, exp(log_lower), -expm1(log_upper))
  list(mean = center, variance = variance, integrated = TRUE, log_score = log_score,
       cdf = probability, log_lower = log_lower, log_upper = log_upper)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Predictive law for one deleted estimate
#'
#' Provides `log_lik.brma()` and deletion diagnostics with a row law at each draw.
#'
#' @section Model and estimand of selected estimate scores:
#' Publication is conditioned on no random effects here. `.effect_scores()` and `.sampling_scores()` average over such effects. With sampling integrated, a block
#' has Gaussian base \eqn{N(m,M)} tilted by \eqn{W(y)/E W(Y)}. The reporting
#' weight is a product over eligible rows or a product over publications of
#' the weight at the smallest eligible p-value. For each row the target is
#' \eqn{p(y_i|y_{-i})} under this law, plus its predictive moments and tails.
#' With sampling conditioned, `.sampling_scores()` has the target. It retains the errors of other estimates.
#'
#' @section Derivation:
#' 1. Expand the Gaussian quadratic in \eqn{y_i} with precision \eqn{Q=M^{-1}}.
#'    Completing the square gives `variance` and `mean` in `.selection_conditional()`
#'    or its batched form `rm_mv_terms()`:
#'    \deqn{v_i=1/Q_{ii},\qquad m_i^*=y_i-v_i[Q(y-m)]_i.}
#' 2. The block normalizer cancels against the marginal density of the remaining
#'    observations. `.conditional_weights()` drops constant product factors.
#'    For best selection replace each candidate rank by its minimum with the
#'    best observed eligible sibling rank, then look up that rank's weight.
#'    An exempt candidate has weight one. Thus with \eqn{w_i} the resulting step,
#'    \deqn{p(x|y_{-i})=\frac{\phi_{v_i}(x-m_i^*)w_i(x)}{E_{X\sim N(m_i^*,v_i)}w_i(X)}.}
#' 3. Return these Gaussian parameters and weights for `.selection_parts()`
#'    and `.selected_moments()`. For conditioned sampling return the integrated
#'    result directly. Batches concatenate draws in their input order.
#'
#' @section What must not change:
#' Use the original SE for thresholds. Rank by p-value even for nonmonotone
#' weights. Permitted case powers multiply the complete log score in
#' `log_lik.brma()`. They leave predictive moments and tails unpowered.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-selection-predictions.R` and `tests/testthat/test-maths-reconstruction.R`.
#'
#' @param a Prepared analysis.
#' @param values,score_only Queries and score flag for `.sampling_scores()`.
#' @return Conditional Gaussian parameters and weights, or the integrated row results.
#' @noRd
.selection_deletion <- function(a, values = a$y, score_only = FALSE) {
  batches <- .selection_batches(a, nrow(a$draws))
  if (length(batches)) {
    parts <- lapply(batches, function(ix) {
      .selection_deletion(.at_rows(a, ix), values, score_only)
    })
    bind <- function(key) do.call(rbind, unname(lapply(parts, "[[", key)))
    if (a$selection$sampling) {
      return(list(mean=bind("mean"), variance=bind("variance"), log_score=bind("log_score"),
                  cdf=bind("cdf"), log_lower=bind("log_lower"), log_upper=bind("log_upper"), integrated=TRUE))
    }
    weights <- lapply(seq_along(a$y), function(i) {
      do.call(rbind, unname(lapply(parts, function(x) x$conditional_weights[[i]])))
    })
    return(list(mean=bind("mean"), variance=bind("variance"), conditional_weights=weights))
  }
  if (a$selection$sampling) return(.sampling_scores(a, values, score_only))
  .selection_conditional(a, .selection_frame(a, a$draws, .location(a), .tau_draws(a)))
}