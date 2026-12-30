# Exact diagonal + one shared Normal source. Never approximate a dense V by
# dropping small eigenvalues. The explicit factor also permits signed loadings.
# See `.rank_one_terms()` for the exact covariance decomposition.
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
# See `.rank_one_terms()` for the sequential joint density.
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

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Normal scores with one shared sampling error
#'
#' `.rank_one_graph()` fits the joint law. `.mv_terms()` uses its joint
#' log density or its estimate deletion moments.
#'
#' @section Model and estimand of a shared sampling factor:
#' At fixed parameters let \eqn{r_i=y_i-m_i=b_i Z+e_i} with independent
#' \eqn{Z\sim N(0,1)} and \eqn{e_i\sim N(0,d_i)}. Here `loading` is \eqn{b},
#' `location` is \eqn{m}, and `noise` is \eqn{d_i=V_{ii}-b_i^2+K_{ii}\tau_i^2}.
#' `.rank_one_plan()` requires diagonal \eqn{K} and an exact sampling
#' decomposition, including constant \eqn{V} with no diagonal remainder.
#' The targets are \eqn{\log p(y)} and the mean and variance of \eqn{Y_i\mid y_{-i}}.
#'
#' @section Derivation:
#' 1. Completing the square for rows \eqn{A} gives \eqn{Z\mid y_A\sim N(c,1/q)},
#'    \deqn{q=1+\sum_{i\in A} b_i^2/d_i,\qquad c=q^{-1}\sum_{i\in A} b_i r_i/d_i.}
#'    The graph starts with `information` \eqn{q=1} and `total` \eqn{qc=0}.
#'    Each next row has mean \eqn{m_i+b_i c} and variance \eqn{d_i+b_i^2/q}.
#'    Updating both sums after scoring gives the joint density by the chain rule.
#' 2. Using all rows instead, integrating the completed square contributes
#'    \eqn{q^{-1/2}}. With `center` \eqn{c} and `error` \eqn{u=r-bc}, the log density is
#'    \deqn{-\tfrac12\left[\sum_i\{\log(2\pi d_i)+u_i^2/d_i\}+\log q+c^2\right].}
#' 3. Expanding the quadratic gives precision \eqn{P=D^{-1}-aa^\top/q} for
#'    \eqn{D=\mathrm{diag}(d)} and `scaled` \eqn{a=D^{-1}b}. Completing the square
#'    in row \eqn{i} gives `variance` \eqn{v_i=1/P_{ii}} and conditional mean
#'    \eqn{y_i-v_i(Pr)_i=y_i-v_i u_i/d_i}.
#'
#' @section What must not change:
#' Preserve loading signs, positive diagonal noise and joint normalization.
#' The product of all leave-one-out conditionals is generally different.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-m1.R`
#' * `tests/testthat/test-model-resolution.R`
#' * `maths/checks/shared-factor.wl`
#'
#' @param a Analysis with a rank-one plan.
#' @param location,tau Draw by row matrices of means and random scales.
#' @param target Joint density for `"joint"`, otherwise conditional moments.
#' @return One log density per draw or matrices of means and variances.
#' @noRd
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
