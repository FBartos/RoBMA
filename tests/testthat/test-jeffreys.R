.jeffreys_data <- function() {
  list(y = c(.32, .10, .55, -.08, .41, .22, .60, .05), se = c(.12, .20, .25, .15, .30, .18, .22, .16),
       x = c(1, -1, .5, -.3, 2, 0, -1.2, .4), g = c(1, 1, 1, 2, 2, 3, 3, 4))
}

.jeffreys_fit <- function(f, ..., sample = 6000) {
  d <- .jeffreys_data()
  f(yi = d$y, ..., measure = "GEN", prior_unit_information_sd = 1, prior_heterogeneity = prior_jeffreys("scale"),
    sample = sample, burnin = 1000, adapt = 1000, chains = 2, seed = 1, convergence_checks = NULL, silent = TRUE)
}

# The density of tau from the definition of the Fisher information
.jeffreys_reference <- function(V, S, tau) {
  Q <- solve(V + tau^2 * S, 2 * tau * S)
  sqrt(sum(Q * t(Q)) / 2) / sqrt(2 * qr(S)$rank)
}

# The posterior of tau and one other parameter on a grid, with mu ~ N(0, 1)
.jeffreys_grid <- function(V, S, other, log_prior = function(o) 0) {
  y <- .jeffreys_data()$y
  u <- seq(log(1e-4), log(300), length.out = 200)
  grid <- expand.grid(u = u, other = other)
  value <- vapply(seq_len(nrow(grid)), function(i) {
    tau <- exp(grid$u[i])
    K <- S(grid$other[i])
    R <- chol(V + tau^2 * K + 1)
    -length(y) / 2 * log(2 * pi) - sum(log(diag(R))) - sum(backsolve(R, y, transpose = TRUE)^2) / 2 +
      log(.jeffreys_reference(V, K, tau)) + grid$u[i] + log_prior(grid$other[i])
  }, 0)
  step <- function(z) if (length(z) == 1L) 1 else c(diff(z), 0) / 2 + c(0, diff(z)) / 2
  p <- exp(value - max(value)) * as.vector(outer(step(u), step(other)))
  list(logml = max(value) + log(sum(p)), log_tau = sum(p * grid$u) / sum(p), other = sum(p * grid$other) / sum(p))
}

.expect_mean <- function(x, reference) {
  error <- stats::sd(x) / sqrt(posterior::ess_mean(matrix(x, ncol = 2)))
  expect_lt(abs(mean(x) - reference), 4 * error + .005)
}

test_that("the prior of the heterogeneity follows from its Fisher information", {
  d <- .jeffreys_data()
  N <- length(d$y)
  Z <- outer(d$g, d$g, "==") * 1
  tau <- c(.003, .1, 1, 20)
  a <- exp(.4 * d$x)
  divergence <- function(A, B) (sum(diag(solve(B, A))) - N - determinant(solve(B, A))$modulus[1]) / 2
  check <- function(value, V, S) {
    M <- function(t) V + t^2 * S
    information <- vapply(tau, function(t) (divergence(M(t), M(t * 1.001)) + divergence(M(t), M(t * .999))) / (t * .001)^2, 0)
    expect_lt(max(abs(value - .5 * log(information / (2 * qr(S)$rank)) - log(tau))), 1e-4)
  }
  factor <- function(a, share, group = d$g) .Call(C_rm_jeffreys, outer(tau, a), d$se^2, rep(share, 4), group)
  V <- diag(d$se^2)
  check(factor(rep(1, N), 0, rep(1, N)), V, diag(N))
  check(factor(a, .3), V, outer(a, a) * (.7 * diag(N) + .3 * Z))
  check(factor(rep(1, N), 1), V, Z)
  V <- V + .01 * Z
  dense <- .Call(C_rm_jeffreys_cov, V, list(diag(N), Z), matrix(c(.6, .4), 4, 2, byrow = TRUE), outer(tau, a),
                 split(seq_len(N), d$g), as.numeric(N))
  check(dense, V, outer(a, a) * (.6 * diag(N) + .4 * Z))
})

test_that("posteriors and marginal likelihoods agree with numerical integration", {
  d <- .jeffreys_data()
  N <- length(d$y)
  Z <- outer(d$g, d$g, "==") * 1
  normal <- prior("normal", list(0, 1))
  share <- seq(.0005, .9995, length.out = 40)
  mixture <- function(rho) (1 - rho) * diag(N) + rho * Z
  V <- diag(d$se^2)
  check <- function(fit, reference, tau = "tau", other = NULL) {
    draws <- .analysis(fit)$draws
    .expect_mean(log(draws[, tau]), reference$log_tau)
    if (!is.null(other)) .expect_mean(draws[, other], reference$other)
    expect_lt(abs(as.numeric(logml(add_marglik(fit))) - reference$logml), .03)
  }
  check(.jeffreys_fit(brma, sei = d$se, prior_effect = normal), .jeffreys_grid(V, function(o) diag(N), 0))
  check(.jeffreys_fit(brma, sei = d$se, cluster = d$g, prior_effect = normal), .jeffreys_grid(V, mixture, share), other = "rho")
  W <- V + .01 * Z
  data <- data.frame(study = d$g, estimate = seq_len(N))
  check(.jeffreys_fit(brma.mv, V = W, random = ~ 1 | study/estimate, data = data, prior_effect = normal),
        .jeffreys_grid(W, mixture, share), other = "rho")
  slope <- seq(-3, 3, length.out = 41)
  fit <- .jeffreys_fit(brma, sei = d$se, scale = ~ x, data = data.frame(x = d$x), prior_effect = normal,
                       prior_scale = prior("normal", list(0, .5)), standardize_continuous_predictors = FALSE)
  reference <- .jeffreys_grid(V, function(o) diag(exp(2 * o * d$x)), slope, function(o) stats::dnorm(o, 0, .5, log = TRUE))
  expect_lt(abs(as.numeric(logml(add_marglik(fit))) - reference$logml), .03)
})

test_that("improper priors without an exact form or a proper posterior are refused", {
  d <- .jeffreys_data()
  flat <- prior_jeffreys("location")
  scale <- prior_jeffreys("scale")
  refused <- function(f, ...) {
    arguments <- utils::modifyList(list(yi = d$y, sei = d$se, measure = "GEN", prior_unit_information_sd = 1, silent = TRUE), list(...))
    expect_error(do.call(f, arguments), class = "RoBMA_improper_prior")
  }
  refused(BMA, prior_heterogeneity = scale)
  refused(BMA, prior_effect = flat)
  refused(brma, prior_heterogeneity = flat)
  refused(brma, prior_effect = scale)
  refused(brma, prior_heterogeneity = scale, weights = rep(1:2, 4))
  refused(brma, scale = ~ x, data = data.frame(x = d$x), prior_scale = flat)
  refused(brma, scale = ~ x, data = data.frame(x = d$x), prior_effect = flat, prior_heterogeneity = scale,
          prior_scale = prior("cauchy", list(0, 1)))
  refused(brma, yi = .2, sei = .1, prior_effect = flat, prior_heterogeneity = scale)
  expect_error(brma.glmm(ai = 1:3, bi = 5:7, ci = c(2, 2, 4), di = 4:6, measure = "OR", prior_effect = flat, silent = TRUE),
               class = "RoBMA_improper_prior")
})
