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

.pair_marginal <- function(a, location, within) {
  bin <- identical(a$family, "binomial")
  fixed <- a$midpoint$distribution == "point"
  p <- a$midpoint$parameters
  parameters <- if (fixed) {
    c(if (bin) stats::qlogis(p$location) else p$location, 0, 0)
  } else if (bin) c(p$alpha, p$beta, -lbeta(p$alpha,p$beta)) else {
    c(p$mean, p$sd, -log(p$sd) - .5*log(2*pi))
  }
  weight <- if (is.null(a$weights)) rep(1,length(a$y)) else a$weights
  input <- cbind(as.matrix(a$counts), weight)
  scores <- .Call(C_rm_pair_scores, location, within, input, c(as.numeric(bin),as.numeric(fixed),parameters),
                  .paired_rules)
  if (any(!is.finite(scores))) {
    index <- which(!is.finite(scores),arr.ind=TRUE)[1L,]
    stop(errorCondition(sprintf("Count integration did not converge for estimate %d, draw %d.",index[2L],index[1L]),
                        class="RoBMA_count_integration_error", call=NULL))
  }
  scores
}
