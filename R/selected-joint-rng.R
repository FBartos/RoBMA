# A replicate is a joint Gaussian vector under the retained context,
# tilted by the publication event. The sampling SE sets the cuts, while
# the integrated covariance sets conditional variances and dependencies.
.publication_error <- function(message) {
  stop(errorCondition(message, call = NULL,
       class = c("RoBMA_publication_rng_error", "RoBMA_numerical_unavailable")))
}

.publication_intervals <- function(mu, sd, se, b, weight) {
  cuts <- (b$z * se - b$sign * mu) / sd
  n <- length(weight)
  hi <- cuts[seq_len(n)]
  lo <- cuts[1L + seq_len(n)]
  mass <- log(weight) + .log_interval_mass(lo, hi)
  if (anyNA(mass) || !any(is.finite(mass))) {
    .publication_error("No publication interval has resolvable positive probability.")
  }
  list(lo = lo, hi = hi, mass = mass, total = .log_total(mass))
}

.publication_index <- function(log_mass) {
  if (length(log_mass) == 1L) return(1L)
  sample.int(length(log_mass), 1L, prob = exp(log_mass - max(log_mass)))
}

.publication_innovation <- function(intervals, sign) {
  j <- .publication_index(intervals$mass)
  lo <- intervals$lo[j]
  hi <- intervals$hi[j]
  # Reflect the right tail before interpolation in log-CDF coordinates.
  right <- lo > 0
  left <- stats::pnorm(if (right) -hi else lo, log.p = TRUE)
  top <- stats::pnorm(if (right) -lo else hi, log.p = TRUE)
  u <- stats::runif(1L)
  z <- stats::qnorm(top + log(u + (1 - u) * exp(left - top)), log.p = TRUE)
  if (!is.finite(z)) .publication_error("A selected Normal innovation is outside numerical range.")
  sign * if (right) -z else z
}

# One eligible anchor is sampled from its selected marginal and the full
# vector is drawn conditionally on that coordinate. The Gaussian update
# also works for singular covariance and retains every exempt neighbour.
.publication_anchor <- function(mu, M, se, b, weight, eligible, ranks, budget) {
  sd <- sqrt(diag(M))
  root <- .prediction_root(M)
  eligible_rows <- which(eligible)
  b$exempt <- rep(FALSE, length(eligible_rows))
  events <- lapply(eligible_rows, function(j) {
    if (sd[j] == 0) {
      local <- b
      local$exempt <- FALSE
      bin <- .selection_regions(local, mu[j], se[j])
      return(list(total = log(weight[bin])))
    }
    .publication_intervals(mu[j], sd[j], se[j], b, weight)
  })
  log_mass <- vapply(events, function(s) s$total, 0)
  best <- !is.null(ranks)
  if (!any(is.finite(log_mass)) || (!best && any(!is.finite(log_mass)))) {
    .publication_error("A deterministic outcome rules out the publication event.")
  }
  for (attempt in seq_len(budget)) {
    # Under best the proposal density is proportional to the Gaussian
    # times the sum of the eligible weights. Its normalizer is the sum
    # of their marginal normalizers. This avoids rejecting rare reports
    # before even one member has reached a positively weighted interval.
    index <- if (best) .publication_index(log_mass) else which.min(log_mass)
    j <- eligible_rows[index]
    noise <- drop(stats::rnorm(nrow(root)) %*% root)
    if (sd[j] > 0) {
      target <- sd[j] * .publication_innovation(events[[index]], b$sign)
      noise <- noise + M[, j] / M[j, j] * (target - noise[j])
      noise[j] <- target
    }
    y <- mu + noise
    bin <- .selection_regions(b, y[eligible], se[eligible])
    scores <- log(weight[bin])
    if (!is.finite(scores[index])) .publication_error("A selected outcome rounded across its cutoff.")
    accept <- if (best) {
      scores[which.min(ranks[bin])] - .log_total(scores)
    } else {
      # The anchor contributes its own selected marginal. Every remaining
      # factor is bounded by the maximum weight, normalized to one.
      sum(scores[-index])
    }
    if (log(stats::runif(1L)) < accept) return(y)
  }
  .publication_error("Joint publication sampling exhausted its proposal budget. Increase max_points_per_scramble or check the publication event.")
}

# Identify D + u u' only when every off-diagonal entry agrees. A dense
# residual is never discarded. Solving on the correlation scale avoids
# using the units of any one outcome as a tolerance.
.publication_factor <- function(M) {
  k <- nrow(M)
  if (k < 3L || any(diag(M) <= 0)) return(NULL)
  sd <- sqrt(diag(M))
  C <- M / tcrossprod(sd)
  diag(C) <- 0
  pivot <- which.max(abs(C))
  if (!length(pivot) || C[pivot] == 0) return(NULL)
  i <- 1L + (pivot - 1L) %% k
  j <- 1L + (pivot - 1L) %/% k
  h <- which.max(pmin(abs(C[i, ]), abs(C[j, ])))
  if (C[j, h] == 0) return(NULL)
  v <- C[i, j] * (C[i, h] / C[j, h])
  if (!is.finite(v) || v <= 0 || v >= 1) return(NULL)
  u <- C[i, ] / sqrt(v)
  u[i] <- sqrt(v)
  if (any(!is.finite(u)) || any(abs(u) >= 1)) return(NULL)
  actual <- tcrossprod(u)
  diag(actual) <- 0
  if (any(abs(actual - C) > (64 * .Machine$double.eps) * abs(C))) return(NULL)
  list(loading = u * sd, residual = sd * sqrt(1 - u^2))
}

# The selected common factor has density proportional to phi(z) times
# the product of selection normalizers at z. Over a stratum each Gaussian
# bin probability is largest at the attainable mean nearest its midpoint.
# Summing these individual upper bounds provides an envelope for any
# nonnegative step weights, including non-monotone and two-sided rules.
.factor_envelope <- function(left, right, center, loading, residual, se, cuts, weight) {
  start <- center + outer(loading, left)
  end <- center + outer(loading, right)
  small <- pmin(start, end)
  large <- pmax(start, end)
  baseline <- min(weight)
  top <- matrix(log(baseline), length(center), length(left))
  for (j in which(weight > baseline)) {
    lo <- se * cuts[j + 1L]
    hi <- se * cuts[j]
    midpoint <- (lo + hi) / 2
    mode <- pmin(large, pmax(small, midpoint))
    unbounded <- !is.finite(mode)
    mode[unbounded] <- 0
    value <- .log_interval_mass((lo - mode) / residual, (hi - mode) / residual)
    value[unbounded] <- 0
    dim(value) <- dim(top)
    value <- value + log(weight[j] - baseline)
    peak <- pmax(top, value)
    present <- is.finite(peak)
    top[present] <- peak[present] + log(exp(top[present] - peak[present]) +
                                           exp(value[present] - peak[present]))
  }
  # The weights have already been divided by their largest value.
  colSums(pmin(top, 0))
}

.publication_tilt <- function(mu, plan, se, b, weight, eligible, budget) {
  loading <- plan$loading
  sd <- plan$residual
  varying <- which(eligible & loading != 0)
  event <- function(z, j) .publication_intervals(mu[j] + z * loading[j], sd[j], se[j], b, weight)
  if (!length(varying)) {
    z <- stats::rnorm(1L)
  } else {
    envelope <- function(left, right) {
      .factor_envelope(left, right, b$sign * mu[varying], b$sign * loading[varying],
                       sd[varying], se[varying], b$z, weight)
    }
    # The two unbounded outer strata are part of the proposal. Refine
    # only a rejected stratum, preserving the target at every attempt.
    left <- c(-Inf, -6:6)
    right <- c(-6:6, Inf)
    bound <- envelope(left, right)
    area <- .log_interval_mass(left, right) + bound
    accepted <- FALSE
    for (attempt in seq_len(budget)) {
      if (!any(is.finite(area))) .publication_error("No resolvable probability for the common publication factor.")
      cell <- .publication_index(area)
      interval <- list(lo = left[cell], hi = right[cell], mass = 0)
      z <- .publication_innovation(interval, 1)
      events <- lapply(varying, function(j) event(z, j))
      density <- sum(vapply(events, function(s) s$total, 0))
      if (density > bound[cell] + 1e-10) .publication_error("The publication factor envelope is unresolved.")
      if (log(stats::runif(1L)) < density - bound[cell]) {
        accepted <- TRUE
        break
      }
      indices <- c(cell, length(left) + 1L)
      right[indices] <- c(z, right[cell])
      left[indices] <- c(left[cell], z)
      bound[indices] <- envelope(left[indices], right[indices])
      area[indices] <- .log_interval_mass(left[indices], right[indices]) + bound[indices]
    }
    if (!accepted) .publication_error("Selected common-factor sampling exhausted its proposal budget.")
  }
  innovation <- numeric(length(mu))
  if (length(varying)) {
    innovation[varying] <- vapply(events, .publication_innovation, 0, sign = b$sign)
  }
  for (j in which(eligible & loading == 0)) {
    innovation[j] <- .publication_innovation(event(z, j), b$sign)
  }
  innovation[!eligible] <- stats::rnorm(sum(!eligible))
  mu + loading * z + sd * innovation
}

# For a nonsingular product block, sample successive selected conditional
# innovations. The omitted conditional normalizers depend on the earlier
# draws and must enter the rejection correction. Constant normalizers cancel.
.publication_product <- function(mu, M, se, b, weight, eligible, budget) {
  # A deterministic coordinate contributes a constant to the product.
  # Keep the support check, then cancel its positive weight before
  # constructing a proposal for the remaining Gaussian coordinates.
  fixed <- diag(M) == 0
  if (any(fixed)) {
    if (any(M[fixed, , drop = FALSE] != 0)) .publication_error("A fixed outcome has nonzero covariance.")
    check <- fixed & eligible
    if (any(check) && any(weight == 0)) {
      local <- b
      local$exempt <- rep(FALSE, sum(check))
      bin <- .selection_regions(local, mu[check], se[check])
      if (any(weight[bin] == 0)) .publication_error("A deterministic outcome rules out the publication event.")
    }
    keep <- !fixed
    if (!any(keep)) return(mu)
    V <- M[keep, keep, drop = FALSE]
    mu[keep] <- if (any(eligible[keep])) {
      .publication_product(mu[keep], V, se[keep], b, weight, eligible[keep], budget)
    } else mu[keep] + .gaussian_sample(V)
    return(mu)
  }
  factor <- .publication_factor(M)
  if (!is.null(factor)) return(.publication_tilt(mu, factor, se, b, weight, eligible, budget))
  order <- c(which(eligible), which(!eligible))
  reordered <- M[order, order, drop = FALSE]
  L <- tryCatch(t(chol(reordered)), error = function(e) NULL)
  if (is.null(L)) return(.publication_anchor(mu, M, se, b, weight, eligible, NULL, budget))
  dependent <- rowSums(lower.tri(reordered) & reordered != 0) > 0
  for (attempt in seq_len(budget)) {
    innovation <- numeric(length(mu))
    accepted <- TRUE
    for (i in seq_len(sum(eligible))) {
      j <- order[i]
      center <- mu[j] + sum(L[i, ] * innovation)
      law <- .publication_intervals(center, L[i, i], se[j], b, weight)
      if (dependent[i] && log(stats::runif(1L)) > law$total) {
        accepted <- FALSE
        break
      }
      innovation[i] <- .publication_innovation(law, b$sign)
    }
    if (accepted) {
      innovation[!eligible[order]] <- stats::rnorm(sum(!eligible))
      y <- mu
      y[order] <- y[order] + drop(L %*% innovation)
      return(y)
    }
  }
  .publication_error("Conditional publication sampling exhausted its proposal budget. Increase max_points_per_scramble or check the publication event.")
}

.selected_joint_rng <- function(a, location, covariance, draws) {
  plan <- a$selection
  b <- a$bias
  n <- nrow(location)
  k <- ncol(location)
  if (!is.matrix(location) || any(!is.finite(location)) || !is.matrix(draws) ||
      nrow(draws) != n || length(covariance) != n || length(b$exempt) != k ||
      anyNA(b$exempt) || length(a$se) != k || any(!is.finite(a$se) | a$se <= 0)) {
    .invalid("Align selection contexts, covariance, draws and sampling errors before replication.")
  }
  parts <- plan$partition
  rows <- unlist(parts, use.names = FALSE)
  if (!setequal(rows, seq_len(k)) || anyDuplicated(rows)) .invalid("Invalid selection partition.")
  block <- integer(k)
  block[rows] <- rep(seq_along(parts), lengths(parts))
  cross <- outer(block, block, "!=")
  budget <- plan$control$max_points_per_scramble * as.double(plan$control$scrambles)
  if (length(budget) != 1L || !is.finite(budget) || budget < 1) .invalid("Missing publication sampling budget.")
  omega <- sprintf("omega[%d]", seq_len(length(b$z) - 1L))
  output <- location
  for (i in seq_len(n)) {
    M <- covariance[[i]]
    if (!is.matrix(M) || !identical(dim(M), c(k, k)) || any(!is.finite(M)) ||
        any(diag(M) < 0) || !isSymmetric(unname(M))) .invalid("Invalid integrated covariance.")
    id <- draws[i, "bias_indicator"]
    if (b$kind[id] != "selection" || all(b$exempt)) {
      output[i, ] <- location[i, ] + .gaussian_sample(M)
      next
    }
    weights <- draws[i, omega]
    if (any(!is.finite(weights) | weights < 0) || !any(weights > 0)) {
      .publication_error("At least one publication bin needs a finite positive weight.")
    }
    weights <- weights / max(weights)
    best <- plan$best[id]
    sets <- if (best) split(seq_len(k), plan$publication_groups) else parts
    if (best) {
      if (length(plan$publication_groups) != k || anyNA(plan$publication_groups) ||
          any(M[outer(plan$publication_groups, plan$publication_groups, "!=")] != 0)) {
        .invalid("Every integrated dependency must be within one publication group.")
      }
    } else if (any(M[cross] != 0)) .invalid("An integrated dependency crosses the selection partition.")
    for (indices in sets) {
      mean <- location[i, indices]
      V <- M[indices, indices, drop = FALSE]
      se <- a$se[indices]
      active <- !b$exempt[indices]
      # With no remaining randomness, conditioning on a positive
      # publication event leaves the fixed outcome unchanged.
      output[i, indices] <- if (all(V == 0) && all(weights > 0)) {
        mean
      } else if (!any(active) || all(weights == 1)) {
        mean + .gaussian_sample(V)
      } else if (best) {
        .publication_anchor(mean, V, se, b, weights, active, plan$ranks[id, ], budget)
      } else .publication_product(mean, V, se, b, weights, active, budget)
    }
  }
  output
}