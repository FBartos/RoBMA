# When V is integrated, the joint selection normalizer cancels in
# estimate deletion. The other observed outcomes determine the Schur
# law and (only under best selection) cap the deleted outcome's rank.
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

.selection_conditional <- function(a, source) {
  n <- nrow(a$draws)
  mu <- source$location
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
.condition_one <- function(K, r, j) {
  if (nrow(K) == 1L || all(K[j,-j] == 0)) return(c(0, K[j,j]))
  E <- eigen(K[-j,-j,drop = FALSE], symmetric = TRUE)
  keep <- E$values > max(E$values) * nrow(K) * .Machine$double.eps * 10
  Q <- E$vectors[,keep,drop = FALSE]
  coef <- drop(Q %*% (drop(crossprod(Q, K[-j,j])) / E$values[keep]))
  v <- K[j,j] - sum(coef * K[-j,j])
  if (abs(v) <= K[j,j] * 64 * nrow(K) * .Machine$double.eps) v <- 0
  if (v < 0) .invalid("Negative conditional variance on the retained subspace.")
  c(sum(coef * r[-j]), v)
}

# Add interval masses in log space. A zero-weight bin contributes -Inf.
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
.selection_step <- function(mu, sd, edges, w, limit = NULL, mass_only = FALSE) {
  n <- length(mu)
  bins <- length(edges) - 1L
  if (!is.matrix(w)) w <- matrix(w, n, bins, byrow = TRUE)
  log_w <- log(w)
  if (length(sd) == 1L && sd == 0) {
    index <- 1L + vapply(mu, function(x) sum(x < edges[-c(1L, length(edges))]), integer(1L))
    mass <- log_w[cbind(seq_len(n), index)]
    if (mass_only) return(mass)
    return(list(log_mass = mass, mean = mu, variance = numeric(n),
                lower = ifelse(mu <= limit, mass, -Inf), upper = ifelse(mu > limit, mass, -Inf)))
  }
  mass <- lower <- upper <- rep(-Inf, n)
  if (!is.null(limit)) z <- (limit - mu) / sd
  standardized <- outer(mu, edges, function(m, x) x - m) / sd
  for (j in seq_len(bins)) {
    lo <- standardized[, j + 1L]
    hi <- standardized[, j]
    mass <- .log_pair_sum(mass, log_w[, j] + .log_interval_mass(lo, hi))
    if (!is.null(limit)) {
      lower <- .log_pair_sum(lower, log_w[, j] + .log_interval_mass(lo, pmin(hi, z)))
      upper <- .log_pair_sum(upper, log_w[, j] + .log_interval_mass(pmax(lo, z), hi))
    }
  }
  if (mass_only) return(mass)
  if (any(!is.finite(mass))) .unsupported("A selection normalizer outside numeric range")
  first <- second <- numeric(n)
  # Adjacent interval endpoints cancel except for changes in weight.
  for (j in seq_len(bins - 1L)) {
    x <- standardized[, j + 1L]
    change <- w[, j] - w[, j + 1L]
    delta <- sign(change) * exp(log(abs(change)) + stats::dnorm(x, log = TRUE) - mass)
    first <- first + delta
    second <- second + x * delta
  }
  list(log_mass = mass, mean = mu + sd * first, variance = sd^2 * (1 + second - first^2),
       lower = lower, upper = upper)
}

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

# Work in offsets from the ordinary conditional mean. The density uses
# the conditional error given the candidate outcome. The moments and CDF
# use its distribution given the other observed errors. In both integrals
# the reciprocal publication probability is a log weight.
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

  # Resolve narrow transitions by splitting at the observed value and
  # all interval walls. Integrate both unbounded tails, using a local
  # scale for the reciprocal normalizer and the analytically known Normal
  # tail mass. A large constant in logZ cancels before exponentiation.
  average <- function(location, sigma, fun) {
    if (sigma == 0) return(fun(location))
    knots <- .selection_knots((c(z, edges) - location)/sigma, spread/sigma)
    if (!independent && (normalizer_sd != spread || !identical(edges, normalizer_edges))) {
      # The event normalizer integrates the original latent law. Its
      # transitions can differ from the conditional row's Schur law.
      extra <- .selection_knots((normalizer_edges - location)/sigma, normalizer_sd/sigma)
      knots <- sort(unique(c(knots, extra)))
    }
    sum(vapply(seq_len(length(knots) - 1L), function(j) {
      stats::integrate(function(x) fun(location + sigma*x) * stats::dnorm(x),
                       knots[j], knots[j+1L], rel.tol = 1e-7, abs.tol = 1e-12)$value
    }, numeric(1L)))
  }
  anchor <- log_normalizer(given)
  numerator <- log(average(given, scale, function(t) exp(anchor - log_normalizer(t)))) - anchor
  normalizer <- log_normalizer(0)
  denominator <- if (independent) 0 else {
    mass <- average(0, noise, function(t) {
      p <- step_at(t)
      exp(p$log_mass + normalizer - p$logZ)
    })
    log(mass) - normalizer
  }
  if (score_only) return(result(numerator - denominator))
  center <- average(0, noise, function(t) {
    p <- step_at(t)
    p$mean * exp(p$log_mass - p$logZ - denominator)
  })
  variance <- average(0, noise, function(t) {
    p <- step_at(t)
    (p$variance + (p$mean - center)^2) * exp(p$log_mass - p$logZ - denominator)
  })
  tail <- function(lower) {
    shift <- if (lower == (z < 0)) given else 0
    base <- stats::pnorm(z, sd = sqrt(total), lower.tail = lower, log.p = TRUE)
    value <- average(shift, noise, function(t) {
      p <- step_at(t)
      correction <- -(shift / noise) * ((t - shift / 2) / noise)
      log_tail <- if (lower) p$lower else p$upper
      exp(correction + log_tail - base - p$logZ - denominator)
    })
    base + log(value)
  }
  result(numerator - denominator, center, variance, tail(TRUE), tail(FALSE))
}

# On deleting i, the previously stored e_i is removed with y_i. Integrate
# the *reciprocal* publication normalizer against the conditional error
# distribution in both the numerator and denominator of the score.
.sampling_deletion <- function(a, source, values = a$y, score_only = FALSE) {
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
      error <- .condition_one(s$known[h,h,drop=FALSE], e, j)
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

.selection_deletion <- function(a, values = a$y, score_only = FALSE) {
  batches <- .selection_batches(a, nrow(a$draws))
  if (length(batches)) {
    parts <- lapply(batches, function(ix) {
      view <- if (is.environment(a)) as.list.environment(a, all.names = TRUE) else a
      view$draws <- a$draws[ix,,drop=FALSE]
      .selection_deletion(view, values, score_only)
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
  source <- .selection_frame(a, a$draws, .location(a), .tau_draws(a))
  if (a$selection$sampling) return(.sampling_deletion(a, source, values, score_only))
  .selection_conditional(a, source)
}