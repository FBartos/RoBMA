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
      M <- source$cov[[i]][rows,rows,drop = FALSE]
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

# Moments and interval probability for the unnormalized scalar row law.
.step_integral <- function(mu, sd, edges, w, limit = Inf) {
  if (sd == 0) {
    value <- w[1L + sum(mu < edges[-c(1L,length(edges))])]
    return(c(value, value*mu, value*mu^2, value*(mu <= limit)))
  }
  z <- (edges - mu)/sd
  hi <- z[-length(z)]
  lo <- z[-1L]
  p <- exp(.log_interval_mass(lo, hi))
  q <- exp(.log_interval_mass(lo, pmax(lo, pmin(hi, (limit - mu)/sd))))
  phi <- stats::dnorm(z)
  term <- z * phi
  term[is.infinite(z)] <- 0
  first <- sum(w * diff(phi))
  second <- sum(w * (p + diff(term)))
  m <- sum(w * p)
  c(m, mu*m + sd*first, mu^2*m + 2*mu*sd*first + sd^2*second, sum(w*q))
}

.selected_moments <- function(a, frame) {
  if (isTRUE(frame$integrated)) return(frame)
  for (j in seq_along(a$y)) {
    w <- frame$conditional_weights[[j]]
    if (is.null(w)) w <- .conditional_weights(a, a$draws, j)
    if (a$bias$exempt[j]) next
    for (i in seq_len(nrow(w))) {
      v <- .step_integral(a$bias$sign * frame$mean[i,j], sqrt(frame$variance[i,j]),
                          a$se[j] * a$bias$z, w[i,])
      frame$mean[i,j] <- a$bias$sign * v[2L]/v[1L]
      frame$variance[i,j] <- v[3L]/v[1L] - frame$mean[i,j]^2
    }
  }
  if (any(!is.finite(frame$variance) | frame$variance <= 0)) .unsupported("Unresolved selected moments")
  frame
}

# On deleting i, the previously stored e_i is removed with y_i. Integrate
# the *reciprocal* publication normalizer against the conditional error
# distribution in both the numerator and denominator of the score.
.sampling_deletion <- function(a, source, values = a$y, score_only = FALSE) {
  b <- a$bias
  s <- a$selection
  n <- nrow(a$draws)
  k <- length(a$y)
  log_score <- probability <- center <- variance <- matrix(0, n, k)
  weights <- a$draws[, sprintf("omega[%d]", seq_len(ncol(s$ranks))), drop = FALSE]
  ordinary <- vapply(seq_len(n), function(i) {
    all(diag(source$G[[i]])[!b$exempt] == 0) || all(weights[i, ] == weights[i, 1L])
  }, logical(1))
  # If the acceptance factor cancels, integrate all latent sources before
  # deletion. A retained random source may connect different publications.
  if (any(ordinary)) {
    mu <- .observed_location(a, .location(a))
    for (i in which(ordinary)) {
      P <- .precision(source$total[[i]] + source$retained_cov[[i]], i)
      variance[i, ] <- 1/diag(P)
      center[i, ] <- a$y - drop(P %*% (a$y - mu[i, ])) * variance[i, ]
      probability[i, ] <- stats::pnorm(values, center[i, ], sqrt(variance[i, ]))
      log_score[i, ] <- stats::dnorm(values, center[i, ], sqrt(variance[i, ]), log=TRUE)
    }
  }
  for (h in s$partition) for (j in seq_along(h)) {
    column <- h[j]
    capped <- .conditional_weights(a, a$draws, column)
    for (i in which(!ordinary)) {
      e <- source$sampled_error[i,h]
      G <- source$G[[i]][h,h,drop=FALSE]
      error <- .condition_one(s$known[h,h,drop=FALSE], e, j)
      residual <- a$y[h] - source$location[i,h]
      effect <- .condition_one(G, residual, j)
      m <- source$mean[i,column] + effect[1L]
      v <- error[2L] + effect[2L]
      if (v <= 0) .unsupported("A deterministic held-out outcome")
      y <- values[column]
      if (all(G == 0) || a$bias$kind[a$draws[i,"bias_indicator"]] != "selection") {
        center[i,column] <- m + error[1L]
        variance[i,column] <- v
        log_score[i,column] <- stats::dnorm(y, center[i,column], sqrt(v), log=TRUE)
        probability[i,column] <- stats::pnorm(y, center[i,column], sqrt(v))
        next
      }
      args <- .selection_args(a, a$draws, i, h, source$location[i,h], G)
      weight <- capped[i,]
      edges <- b$z * a$se[column]
      sign <- b$sign
      z <- y - m - error[1L]
      log_normalizer <- function(ei) {
        args[[1L]][j] <- source$mean[i,column] + ei
        .selection_native(a$y[h], args)
      }
      given <- error[1L] + error[2L]/v * z
      scale <- sqrt(effect[2L]*error[2L]/v)
      bin <- .selection_regions(b, replace(a$y, column, y), a$se)[column]
      # The marginal density of y uses e_i | y_i. The mass, moments
      # and CDF use e_i | e_-i. Both calculations integrate the same event.
      independent <- all(G[j,-j] == 0) && !s$best[a$draws[i,"bias_indicator"]]
      if (independent) {
        # The integrals for the retained rows cancel. For each value of
        # e_i the normalized scalar response has unit mass.
        log_normalizer <- function(ei) {
          if (b$exempt[column]) return(0)
          log(.step_integral(sign*(m+ei), sqrt(effect[2L]), edges, weight)[1L])
        }
      }
      last <- NULL
      converged <- FALSE
      rules <- if (effect[2L] == 0) list() else .paired_rules[-1L]
      for (rule in rules) {
        x <- rule[, 1L]
        q <- exp(rule[, 2L] + stats::dnorm(x, log = TRUE))
        ei <- error[1L] + sqrt(error[2L])*x
        numer <- sum(q * exp(-vapply(given + scale*x, log_normalizer, 0)))
        if (score_only && independent) {
          out <- c(log(numer), NA_real_, NA_real_, NA_real_)
          if (!is.null(last) && is.finite(out[1L]) && abs(out[1L] - last[1L]) < 1e-5) {
            converged <- TRUE
            break
          }
          last <- out
          next
        }
        pieces <- vapply(ei, function(t) {
          .step_integral(sign*(m+t), sqrt(effect[2L]), edges, weight, sign*y) *
            exp(-log_normalizer(t))
        }, numeric(4))
        v0 <- drop(pieces %*% q)
        out <- c(log(numer/v0[1L]), v0[2:4]/v0[1L])
        if (!is.null(last) && all(is.finite(out)) && max(abs(out-last)) < 1e-5) {
          converged <- TRUE
          break
        }
        last <- out
      }
      if (!converged) {
        # Resolve sharp walls on the original outcome scale, including
        # deterministic residuals where the bin probabilities jump.
        average <- function(location, sigma, fun) {
          if (sigma == 0) return(fun(location))
          split <- (c(y, sign*edges) - m - location)/sigma
          knots <- sort(unique(c(-12, 0, 12, split[is.finite(split) & abs(split) < 12])))
          sum(vapply(seq_len(length(knots)-1L), function(l) {
            stats::integrate(function(t) stats::dnorm(t) * vapply(location+sigma*t, fun, 0),
                             knots[l], knots[l+1L], rel.tol=1e-7, abs.tol=1e-12)$value
          }, 0))
        }
        numer <- average(given, scale, function(t) exp(-log_normalizer(t)))
        den <- if (independent) 1 else average(error[1L], sqrt(error[2L]), function(t) {
          .step_integral(sign*(m+t), sqrt(effect[2L]), edges, weight)[1L]*exp(-log_normalizer(t))
        })
        out <- c(log(numer/den), rep(NA_real_, 3L))
        if (!score_only) for (component in 2:4) out[component] <-
          average(error[1L], sqrt(error[2L]), function(t) {
            .step_integral(sign*(m+t), sqrt(effect[2L]), edges, weight, sign*y)[component] *
              exp(-log_normalizer(t))
          }) / den
        if (!is.finite(out[1L]) || (!score_only && any(!is.finite(out)))) {
          .unsupported("Unresolved sampling-conditioned deletion integral")
        }
      }
      log_score[i,column] <- stats::dnorm(z, sd = sqrt(v), log = TRUE) + log(weight[bin]) + out[1L]
      center[i,column] <- sign*out[2L]
      variance[i,column] <- out[3L] - out[2L]^2
      probability[i,column] <- if (sign == 1) out[4L] else 1-out[4L]
    }
  }
  list(mean = center, variance = variance, integrated = TRUE, log_score = log_score, cdf = probability)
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
                  cdf=bind("cdf"), integrated=TRUE))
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
