test_that("Gaussian reconstruction has the dense conditional mean and covariance", {
  V <- matrix(c(.4, .12, .12, .25), 2)
  G <- matrix(c(.25, -.04, -.04, .16), 2)
  mu <- c(.1, -.25)
  y <- c(.55, -.08)
  # The zero vector and coordinate vectors recover the affine map exactly.
  eps <- rbind(numeric(4), diag(4))
  loc <- matrix(mu, 5, 2, byrow = TRUE)
  one <- matrix(1, 5, 2)
  w <- matrix(1, 5, 1)
  retained <- .Call(C_rm_reconstruct_retained, 2L, list(G), w, one, eps[, 3:4])
  expect_equal(crossprod(retained), G, tolerance = 1e-12)
  expect_equal(.Call(C_rm_project, as.numeric(V), c(.1, .6)),
               drop(c(.1, .6) %*% chol(V)), tolerance = 1e-12)
  out <- .Call(C_rm_reconstruct_sampling, V, y, list(G), w, list(one), 0L,
               loc, eps[, 1:2], eps[, 3:4], TRUE)
  # Multiply the two Gaussian densities as functions of the error.
  conditional <- solve(solve(V) + solve(G))
  center <- drop(conditional %*% solve(G, y - mu))
  expect_equal(out$e[1, ], center, tolerance = 1e-12)
  expect_equal(crossprod(sweep(out$e[-1, ], 2, center)), conditional, tolerance = 1e-12)
  expect_equal(out$candidate, loc + out$e, tolerance = 1e-12)
})

test_that("deleting part of a best event integrates the original two-row kernel", {
  # The retained outcome wins, but its candidate can lose at the retained error.
  se <- .3
  tau <- .25
  q <- .2
  y <- c(-.14, .2)
  e <- c(.05, -.15)
  V <- diag(se^2, 2)
  G <- diag(tau^2, 2)
  a <- list(y = y, se = rep(se, 2),
    draws = matrix(c(1, 1, q), 1, dimnames = list(NULL, c("bias_indicator", "omega[1]", "omega[2]"))),
    bias = list(kind = "selection", sign = 1, z = c(Inf, 0, -Inf), cuts = c(0, .5, 1),
                direct = .5, reflected = numeric(), reflected_flags = 0,
                exempt = c(FALSE, FALSE), region = c(2L, 1L)),
    selection = list(known = V, partition = list(1:2), publication_groups = c(1L, 1L),
                     ranks = matrix(1:2, 1), best = TRUE,
                     control = set_selection_likelihood_control(relative_tolerance = 1e-6)))
  frame <- list(location = rbind(e), mean = matrix(0, 1, 2), sampled_error = rbind(e),
                G = list(G), total = list(G + V))
  # Integrate over the original sampling error. Integrating out Y1 given
  # error t gives ordinary Gaussian moments because observed Y2 wins.
  average <- function(f) {
    integrate(function(t) {
      both_miss <- pnorm(-t/tau) * pnorm(-e[2]/tau)
      dnorm(t, sd = se) * f(t) / (1 - (1 - q) * both_miss)
    }, -Inf, Inf, rel.tol = 1e-10)$value
  }
  norm <- average(function(t) 1)
  score <- log(average(function(t) dnorm(y[1], t, tau)) / norm)
  center <- average(identity) / norm
  variance <- average(function(t) (t - center)^2 + tau^2) / norm
  lower <- average(function(t) pnorm(y[1], t, tau)) / norm
  row <- .sampling_deletion(a, frame)
  cluster <- .cluster_sampling_score(a, frame, 1L, 1:2, 1L, .cluster_designs(a$selection$control))
  observed <- c(row$log_score[1, 1], row$mean[1, 1], row$variance[1, 1], row$cdf[1, 1], cluster)
  expect_lt(max(abs(observed - c(score, center, variance, lower, score))), 1e-5)
})

test_that("projection averages normalized conditional densities with the z Jacobian", {
  se <- c(.3, .45)
  sd <- c(.42, .55)
  mu <- c(.08, -.15)
  load <- c(.12, -.09)
  H <- tcrossprod(load)
  I <- diag(sd^2)
  grid <- c(-1.3, -.2, .4, 1.6)
  side <- integer(length(grid))
  ctrl <- set_selection_likelihood_control(relative_tolerance = 1e-6)
  args <- list(mu, as.numeric(I), se, 0, c(1, .25), c(1, 2), c(1, 1),
               c(1, 1, 512, 8192, 8, 1e-6, 1), 0)
  reference <- function(i, z) {
    j <- 3 - i
    integrate(function(t) {
      ci <- mu[i] + t * load[i]
      cj <- mu[j] + t * load[j]
      other <- pnorm(-cj / sd[j])
      mass <- 1 - .75 * pnorm(-ci / sd[i]) * other
      win <- if (z > 0) 1 else 1 - .75 * other
      dnorm(t) * se[i] * dnorm(se[i] * z, ci, sd[i]) * win / mass
    }, -Inf, Inf, rel.tol = 1e-10)$value
  }
  truth <- sapply(1:2, function(i) vapply(grid, function(z) reference(i, z), 0))
  direct <- sapply(1:2, function(i) .project_event(args, H, I, i, grid, side, ctrl))
  native <- .Call(C_rm_projection, args, H, grid, side)
  expect_equal(direct, truth, tolerance = 1e-5)
  expect_equal(native, rowSums(truth), tolerance = 1e-5)
})

test_that("best selection samples the lowest rank with nonmonotone weights", {
  set.seed(1481L)
  w <- c(.45, 1, .15)
  cuts <- c(0, .2, .5, 1)
  b <- list(kind = "selection", sign = 1, exempt = c(FALSE, FALSE), cuts = cuts,
            z = qnorm(1 - cuts), direct = cuts[2:3], reflected = numeric())
  plan <- list(partition = list(1:2), publication_groups = c(1L, 1L), ranks = matrix(1:3, 1),
               best = TRUE, control = list(max_points_per_scramble = 256L, scrambles = 1L))
  n <- 1800L
  draws <- matrix(rep(c(1, w), each = n), n, 4,
                  dimnames = list(NULL, c("bias_indicator", sprintf("omega[%d]", 1:3))))
  out <- .selected_joint_rng(list(se = c(1, 1), bias = b, selection = plan),
                             matrix(0, n, 2), rep(list(diag(2)), n), draws)
  # Before selection both p-values are uniform and independent.
  mass <- -diff((1 - cuts)^2) * w
  prob <- mass / sum(mass)
  freq <- tabulate(findInterval(pnorm(-pmax(out[, 1], out[, 2])), cuts), 3) / n
  expect_true(all(abs(freq - prob) < 5 * sqrt(prob * (1 - prob) / n)))
})
