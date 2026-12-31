test_that("joint density, row deletion and latent conditioning use the same owned scales", {
  y <- c(.3, -.5, .2)
  mu <- c(.1, -.2, .4)
  V <- matrix(c(.4, .1, -.05, .1, .6, .08, -.05, .08, .3), 3)
  a <- c(.2, .5, .3)
  b <- c(.4, .1, .2)
  G <- .7 * tcrossprod(a) + .3 * diag(b^2)
  M <- V + G
  r <- y - mu
  kernels <- list(matrix(1, 3, 3), diag(3))
  weights <- rbind(c(.7, .3))
  scales <- list(rbind(b), rbind(a))
  blocks <- list(c(3L, 1L, 2L))
  terms <- function(joint) {
    .Call(C_rm_mv_terms, y, rbind(mu), V, kernels, weights, scales, 2:1, blocks, joint)
  }
  joint <- -.5 * (3 * log(2 * pi) + log(det(M)) + sum(r * solve(M, r)))
  expect_equal(as.numeric(terms(TRUE)), joint, tolerance = 1e-12)

  deletion <- terms(FALSE)
  for (i in seq_along(y)) {
    reg <- solve(M[-i, -i], M[-i, i])
    expect_equal(deletion$mean[1, i], mu[i] + sum(reg * r[-i]), tolerance = 1e-12)
    expect_equal(deletion$variance[1, i], M[i, i] - sum(reg * M[-i, i]), tolerance = 1e-12)
  }
  latent <- .Call(C_rm_mv_cond_moments, rbind(mu), rbind(r), V, kernels, weights, scales, 2:1, blocks)
  posterior <- solve(solve(G) + solve(V))
  expect_equal(drop(latent$mean), mu + drop(posterior %*% solve(V, r)), tolerance = 1e-12)
  expect_equal(drop(latent$variance), diag(posterior), tolerance = 1e-12)
})

test_that("the JAGS and post-fit selected factors use the same powered integral", {
  se <- c(.4, .25)
  within <- c(.3, .2)
  sigma <- sqrt(se^2 + within^2)
  mu <- c(.16, -.25)
  y <- c(-.55, .4)
  cuts <- c(1, -.5)
  w <- c(.6, 1, .15)
  power <- c(1.7, .8)
  # Negative orientation, with row two exempt.
  integrate_bin <- function(lo, hi) {
    stats::integrate(stats::dnorm, lo, hi, mean = mu[1], sd = sigma[1], rel.tol = 1e-12)$value
  }
  edges <- -se[1] * cuts
  mass <- sum(w * c(integrate_bin(-Inf, edges[1]), integrate_bin(edges[1], edges[2]),
                    integrate_bin(edges[2], Inf)))
  ref <- power * (stats::dnorm(y, mu, sigma, log = TRUE) + c(log(w[1] / mass), 0))
  actual <- .Call(C_rm_normal_selection_loglik, y, se, rbind(mu), rbind(within),
                  c(Inf, cuts, -Inf), -1, c(FALSE, TRUE), c(1L, 3L), rbind(w), power)
  expect_equal(drop(actual), ref, tolerance = 1e-11)

  if (!("RoBMA" %in% rjags::list.modules())) {
    rjags::load.module("RoBMA", path = dirname(getLoadedDLLs()[["RoBMA"]][["path"]]), quiet = TRUE)
  }
  code <- "model { ll <- logdensity.rmunisel(x[],m[],prec[],se[],cut[],w[],reg[],eligible[],power[]) }"
  con <- textConnection(code)
  on.exit(close(con))
  data <- list(x = -y, m = -mu, prec = 1 / sigma^2, se = se, cut = cuts, w = w,
               reg = c(1, 3), eligible = c(1, 0), power = power)
  model <- rjags::jags.model(con, data = data, n.adapt = 0, quiet = TRUE)
  ll <- rjags::coda.samples(model, "ll", 1, progress.bar = "none")[[1L]]
  expect_equal(as.numeric(ll), sum(ref), tolerance = 1e-11)
})

test_that("step moments normalize while split tails retain their original mass", {
  mu <- .2
  sd <- .8
  limit <- -.3
  edges <- c(Inf, .7, -.8, -Inf)
  w <- c(.6, .15, 1)
  integral <- function(k, lo = -Inf, hi = Inf) {
    sum(vapply(seq_along(w), function(j) {
      a <- max(lo, edges[j + 1L])
      b <- min(hi, edges[j])
      if (a >= b) return(0)
      w[j] * stats::integrate(function(x) x^k * stats::dnorm(x, mu, sd), a, b, rel.tol = 1e-12)$value
    }, 0))
  }
  mass <- integral(0)
  mean <- integral(1) / mass
  ref <- c(log(mass), mean, integral(2) / mass - mean^2,
           log(integral(0, hi = limit)), log(integral(0, lo = limit)))
  got <- .Call(C_rm_selection_step, mu, sd, edges, rbind(w), limit, FALSE)
  expect_equal(drop(got), ref, tolerance = 1e-11)
})

test_that("the z curve averages conditional ratios before removing the reporting weight", {
  # Only the positive half-line is reported. The retained context varies.
  center <- .15
  outer <- .55
  inner <- 1.1
  threshold <- 1.4
  m <- function(u) center + outer * u
  average <- function(f) {
    stats::integrate(function(u) {
      stats::dnorm(u) * f(m(u)) / stats::pnorm(m(u) / inner)
    }, -12, 12, rel.tol = 1e-11)$value
  }
  evaluate <- function(grid = NULL, weights = NULL) {
    result <- .Call(C_rm_z_cluster, matrix(center), matrix(outer), matrix(inner), 0,
                    rbind(c(0, 1)), FALSE, grid, weights, threshold, 1e-8)
    expect_equal(result$fail_code, 0L)
    drop(result$values)
  }
  tail <- function(m) {
    stats::pnorm(-threshold, m, inner) + stats::pnorm(threshold, m, inner, lower.tail = FALSE)
  }
  expect_equal(evaluate(), c(average(function(m) 1), average(tail)), tolerance = 1e-7)
  grid <- c(-.5, .8)
  density <- function(z) average(function(m) stats::dnorm(z, m, inner))
  expect_equal(evaluate(grid), vapply(grid, density, 0), tolerance = 1e-7)
  expect_equal(evaluate(grid, rbind(c(0, 1))), c(0, density(.8)), tolerance = 1e-7)
})
