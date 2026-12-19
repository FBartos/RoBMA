# Exact diagonal + one shared Normal source. Never approximate a dense V by
# dropping small eigenvalues. The explicit factor also permits signed loadings.
.rank_one_plan <- function(V, kernels, factor, use) {
  if (length(kernels) != 1L || nrow(V) < 2L) return(NULL)
  K <- kernels[[1L]]
  if (any(K[row(K) != col(K)] != 0) || any(diag(K) <= 0)) return(NULL)
  if (!is.null(factor) && ncol(factor$loading) == 1L && all(factor$diagonal[use] > 0)) {
    return(list(loading = factor$loading[use, 1L], diagonal = factor$diagonal[use], kernel = diag(K)))
  }
  if (!all(V == V[1L, 1L])) return(NULL)
  list(loading = rep(sqrt(V[1L, 1L]), nrow(V)), diagonal = numeric(nrow(V)), kernel = diag(K))
}

# Each observed value updates the posterior precision and natural mean of the
# shared Normal. The product of predictive densities is the joint likelihood.
.rank_one_graph <- function(spec, code, data) {
  plan <- spec$mv$rank_one
  data <- c(data, list(y = spec$y, loading = plan$loading, known = plan$diagonal, kernel = plan$kernel))
  code <- c(code, "information[1] <- 1", "total[1] <- 0", "for(i in 1:N){",
    "  noise[i] <- known[i] + kernel[i] * spread[i]^2",
    "  center[i] <- meanY[i] + loading[i] * total[i] / information[i]",
    "  y[i] ~ dnorm(center[i], 1 / (noise[i] + loading[i]^2 / information[i]))",
    "  information[i+1] <- information[i] + loading[i]^2 / noise[i]",
    "  total[i+1] <- total[i] + (y[i] - meanY[i]) * loading[i] / noise[i]", "}")
  list(code = code, data = data)
}

.rank_one_terms <- function(a, location, tau, target) {
  plan <- a$mv$rank_one
  noise <- sweep(sweep(tau^2, 2L, plan$kernel, "*"), 2L, plan$diagonal, "+")
  if (any(noise <= 0)) .invalid("The diagonal variance must be positive for a shared sampling error.")
  residual <- sweep(-location, 2L, a$y, "+")
  scaled <- sweep(1 / noise, 2L, plan$loading, "*")
  information <- 1 + drop(scaled %*% plan$loading)
  center <- rowSums(scaled * residual) / information
  error <- residual - tcrossprod(center, plan$loading)
  if (target == "joint") {
    return(-.5 * (rowSums(log(2 * pi * noise) + error^2 / noise) + log(information) + center^2))
  }
  variance <- 1 / (1 / noise - scaled^2 / information)
  list(mean = sweep(-variance * error / noise, 2L, a$y, "+"), variance = variance)
}
