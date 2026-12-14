# Probability-normalized Gauss-Hermite rules for a standard Normal.
# The Jacobi recurrence gives the log weights without squaring tiny
# first components of numerically computed eigenvectors.
.hermite_rule <- function(n) {
  J <- matrix(0, n, n)
  J[cbind(seq_len(n-1L),2:n)] <- sqrt(seq_len(n-1L))
  x <- eigen(J+t(J), symmetric=TRUE, only.values=TRUE)$values
  a <- rep(1,n)
  b <- x
  for (i in 2:(n-1L)) {
    next_b <- (x*b - sqrt(i-1)*a)/sqrt(i)
    a <- b
    b <- next_b
  }
  log_weight <- -log(n) - 2*log(abs(b))
  cbind(x, log_weight + .5*(log(2*pi) + x^2))
}
.paired_rules <- lapply(c(9L, 15L, 25L, 41L, 67L, 105L), .hermite_rule)

.count_scores <- function(a) {
  tau <- .tau_draws(a)
  location <- .cluster_location(a,a$draws,.location(a),tau)
  .pair_marginal(a, location, .within(a, a$draws, tau))
}

# Gauss-Legendre on (0,1). Integrating in prior probability, rather than
# density times dx, includes the normalization of every truncated law.
.midpoint_rule <- function(n) {
  x <- cos(pi * (seq_len(n) - .25) / (n + .5))
  for (iteration in 1:10) {
    previous <- rep(1, n)
    current <- x
    for (j in 2:n) {
      next_value <- ((2*j - 1) * x * current - (j - 1) * previous) / j
      previous <- current
      current <- next_value
    }
    derivative <- n * (previous - x * current) / (1 - x^2)
    change <- current / derivative
    if (max(abs(change)) < 1e-15) break
    x <- x - change
  }
  weight <- 1 / ((1 - x^2) * derivative^2)
  if (max(abs(change)) >= 1e-15 || abs(sum(weight)-1) > 1e-10) {
    stop("Unable to construct the midpoint quadrature rule.", call. = FALSE)
  }
  list(probability = (1 + x)/2, weight = weight)
}
.midpoint_rules <- lapply(c(30L, 50L, 75L, 100L, 150L, 200L, 300L, 450L,
                            600L, 800L, 1000L, 1200L), .midpoint_rule)

.midpoint_failure <- function(bin, j, draw, changes, reason = "grid_nonconvergence") {
  message <- if (reason == "grid_nonconvergence") {
    sprintf("The midpoint grid did not converge for estimate %d, draw %d. Inspect the midpoint prior and arm counts.", j, draw)
  } else sprintf("Count integration did not converge for estimate %d, draw %d.", j, draw)
  stop(errorCondition(message, call = NULL,
    class = c(if (reason == "grid_nonconvergence") "RoBMA_glmm_grid_nonconvergence",
              "RoBMA_count_integration_error", "RoBMA_glmm_numerical_error"),
    outcome_type = if (bin) "bin" else "pois", method = if (reason == "grid_nonconvergence") "grid" else "adaptive",
    reason = reason, observation = j, draw = draw, nuisance_changes = changes))
}

.midpoint_nodes <- function(law, rule, bin, endpoints) {
  u <- rule$probability
  w <- rule$weight
  if (endpoints) {
    w <- w * (pi/2) * sin(pi*u)
    u <- sin((pi/2)*u)^2
  }
  x <- BayesTools::bt_quantile(law, u)
  if (bin) x <- stats::qlogis(x)
  list(node = x, log_weight = log(w))
}

# The native one-dimensional rule integrates the shared Normal effect
# conditionally at every midpoint. Integrate both powered arm likelihoods
# together before averaging over the (unpowered) midpoint prior.
.midpoint_average <- function(mu, sigma, row, nodes, bin) {
  total <- matrix(-Inf, length(mu), 1L)
  for (i in seq_along(nodes$node)) {
    x <- nodes$node[i]
    if (!is.finite(x)) return(rep(NA_real_, length(mu)))
    # In a Poisson pair the sum of rates is at least twice the geometric
    # mean. An unrepresentable geometric mean gives zero representable
    # likelihood at every value of the shared effect.
    if (!bin && x + mean(log(row[1L, 3:4])) + log(row[1L,5]) > log(.Machine$double.xmax)) next
    current <- .Call(C_rm_pair_scores, mu, sigma, row, c(as.numeric(bin), 1, x, 0, 0), .paired_rules)
    value <- current + nodes$log_weight[i]
    total <- pmax(total, value) + log1p(exp(-abs(total - value)))
  }
  as.numeric(total)
}

.midpoint_grid <- function(law, bin, location, within, input, rules = .midpoint_rules) {
  result <- matrix(NA_real_, nrow(location), ncol(location))
  rows <- seq_len(nrow(location))
  # Reuse prior quantiles across observations. Focus subsequent refinements
  # on rows whose own last two log scores have yet to stabilize.
  grids <- vector("list", length(rules))
  endpoint_grids <- vector("list", length(rules))
  retry <- law$distribution %in% c("gamma", "lognormal", "invgamma")
  for (j in seq_len(ncol(location))) {
    constant <- all(location[,j] == location[1L,j]) && all(within[,j] == within[1L,j])
    active <- if (constant) 1L else rows
    for (endpoints in if (retry) c(FALSE, TRUE) else FALSE) {
      previous <- rep(NA_real_, nrow(location))
      delta <- rep(Inf, nrow(location))
      for (k in seq_along(rules)) {
        if (endpoints) {
          if (is.null(endpoint_grids[[k]])) endpoint_grids[[k]] <- .midpoint_nodes(law, rules[[k]], bin, TRUE)
          nodes <- endpoint_grids[[k]]
        } else {
          if (is.null(grids[[k]])) grids[[k]] <- .midpoint_nodes(law, rules[[k]], bin, FALSE)
          nodes <- grids[[k]]
        }
        value <- .midpoint_average(location[active,j,drop=FALSE], within[active,j,drop=FALSE],
                                   input[j,,drop=FALSE], nodes, bin)
        change <- abs(value - previous[active])
        change[!is.finite(change)] <- Inf
        changes <- cbind(change, delta[active])
        accepted <- change <= 1e-6 & delta[active] <= 1e-6
        result[active[accepted],j] <- value[accepted]
        delta[active] <- change
        previous[active] <- value
        active <- active[!accepted]
        if (!length(active)) break
      }
      if (!length(active)) break
    }
    if (length(active)) .midpoint_failure(bin, j, active[1L], changes[which(!accepted)[1L], ])
    if (constant) result[,j] <- result[1L,j]
  }
  result
}

.pair_marginal <- function(a, location, within) {
  bin <- identical(a$family, "binomial")
  law <- a$midpoint
  p <- law$parameters
  weight <- if (is.null(a$weights)) rep(1,length(a$y)) else a$weights
  input <- cbind(as.matrix(a$counts[c("x1", "x2", "n1", "n2")]), weight)
  storage.mode(input) <- "double"
  fixed <- law$distribution == "point"
  parameters <- if (fixed) {
    c(if (bin) stats::qlogis(p$location) else p$location, 0, 0)
  } else if (bin && law$distribution == "beta" && law$lower == 0 && law$upper == 1) {
    c(p$alpha, p$beta, -lbeta(p$alpha,p$beta))
  } else if (!bin && law$distribution == "normal" && law$lower == -Inf && law$upper == Inf) {
    c(p$mean, p$sd, -log(p$sd) - .5*log(2*pi))
  } else return(.midpoint_grid(law, bin, location, within, input))
  scores <- .Call(C_rm_pair_scores, location, within, input, c(as.numeric(bin),as.numeric(fixed),parameters),
                  .paired_rules)
  if (any(!is.finite(scores))) {
    index <- which(!is.finite(scores),arr.ind=TRUE)[1L,]
    .midpoint_failure(bin, index[2L], index[1L], NULL, "adaptive_nonconvergence")
  }
  scores
}
