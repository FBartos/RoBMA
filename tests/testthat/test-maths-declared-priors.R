test_that("default SDs use retained information and the fitted prior units", {
  d <- data.frame(y = c(.2, .4, .1, -.2), se = c(.2, .1, .4, .3),
                  n = c(30, 200, 15, 20), x = c(-1, NA, 1, 0))
  expect_warning(fit <- brma(yi = y, sei = se, ni = n, mods = ~ x, data = d, measure = "GEN",
                            rescale_priors = 1.5, only_priors = TRUE, silent = TRUE),
                 class = "RoBMA_missing_rows")
  a <- fit$analysis
  u <- sqrt((30 + 15 + 20) / (25 + 6.25 + 100 / 9))
  expect_equal(a$unit, u)
  expect_equal(a$priors$mu_x$parameters$sd, 1.5 * u / 4)
  expect_equal(a$priors$tau$parameters$sd, 1.5 * u / 4)
  expect_equal(a$priors$tau$lower, 0)
  expect_equal(.unit_sd("OR", NULL, .1, 100), 2)
  expect_equal(.unit_sd("SMD", .7, .1, 100), .7)
})

test_that("Dirichlet variance shares retain their joint law and gated amounts", {
  split <- .split_variance(c("A", "B", "C"), c(C = 5, A = 2, B = 3), "top")
  draws <- cbind(topshare1 = c(.2, .4), topshare2 = c(.25, .5),
                 randomGate1 = c(1, 0), randomGate2 = c(0, 0), randomGate3 = c(1, 0))
  # Evaluate the independent fraction density in simplex coordinates.
  w <- c(.2, .2, .6)
  log_beta <- function(j) {
    p <- split$laws[[j]]$parameters
    dbeta(draws[1, j], p$alpha, p$beta, log = TRUE)
  }
  expect_equal(unname(log_beta(1) + log_beta(2)) - log(1 - w[1]),
               lgamma(10) - sum(lgamma(c(2, 3, 5))) + sum(c(1, 2, 4) * log(w)))
  mv <- list(component_plan = list(laws = split$laws, shares = split$values, owners = 1:3),
             blocks = list(A = 1, B = 2, C = 3), independent = TRUE, component_names = LETTERS[1:3])
  variance <- list(priors = list(tau = prior("point", list(.7))),
                   nulls = list(tau = prior("point", list(0))))
  mv <- .component_switches(mv, variance)$mv
  expected <- rbind(c(.2, 0, .6), c(0, 0, 0))
  expect_equal(unname(.evaluate_components(mv, draws, FALSE)), expected)
  expect_equal(.total_sd(list(mv = mv, draws = draws), .7), c(sqrt(.8 * .7^2), 0))
})

test_that("the group covariance uses labels and the full supplied scale", {
  k <- matrix(c(4, 1, -2, 1, 9, 0, -2, 0, 4), 3,
              dimnames = list(letters[1:3], letters[1:3]))
  z <- rbind(c(0, 1), c(1, 0), c(0, 1))
  # The minimum correlation is -1/2 at an unused level.
  g <- matrix(c(1, 4/9, 4/9, 1), 2)
  expect_equal(.group_kernel(factor(c("b", "a", "b")), k[, 3:1], "cor0"), z %*% g %*% t(z))
})

test_that("latent covariance and Jeffreys corrections agree with normal score moments", {
  z <- rbind(c(1, 0), c(0, 1), c(1, 0))
  x <- c(-1, .2, .7)
  draws <- cbind(tau = c(.3, .5, .2), rho = c(0, .4, 1), slope = c(.1, -.3, .5))
  a <- list(y = numeric(3), se = c(.15, .25, .4), cluster = c(1, 2, 1),
            multilevel = TRUE, draws = draws,
            scale = list(ids = c("base", "slope"), terms = c("intercept", "x"),
                         matrix = cbind(base = 1, slope = x)))
  # Three-point quadrature integrates each standard normal moment through degree five.
  grid <- as.matrix(expand.grid(rep(list(c(-1, 0, 1)), 3)))
  mass <- apply(ifelse(grid == 0, 2/3, 1/6), 1, prod)
  for (dense in c(FALSE, TRUE)) {
    v <- diag(a$se^2)
    if (dense) {
      v <- v + .012 * tcrossprod(z)
      a$V <- v
      a$multilevel <- FALSE
      a$priors <- list(rho = prior("beta", list(1, 1)))
      a$mv <- list(kernel = list(diag(3), tcrossprod(z)), blocks = list(1, 2),
                   partition = list(c(1L, 3L), 2L))
      a$mv$jeffreys_rank <- .jeffreys_rank(a)
      expect_equal(a$mv$jeffreys_rank, c(3, 3, 2))
    }
    expect_equal(.sampling_cov(a), v)
    target <- vapply(1:3, function(i) {
      t <- draws[i, "tau"]
      rho <- draws[i, "rho"]
      sd <- exp(log(t) + x * draws[i, "slope"])
      load <- diag(sd) %*% cbind(sqrt(1 - rho) * diag(3), sqrt(rho) * z)
      random <- tcrossprod(load)
      expect_equal(.tau_draws(a, TRUE)[i, 1], mean(sd))
      expect_equal(unname(.latent_cov(a, i)), random)
      residual <- sqrt(3) * grid %*% chol(v + random)
      loglik <- function(u) {
        m <- v + (u / t)^2 * random
        -.5 * (3 * log(2 * pi) + as.numeric(determinant(m)$modulus) +
                 rowSums((residual %*% solve(m)) * residual))
      }
      step <- t * 1e-5
      score <- (loglik(t + step) - loglik(t - step)) / (2 * step)
      log(t * sqrt(sum(mass * score^2) / (2 * qr(load)$rank)))
    }, 0)
    expect_equal(.jeffreys_factor(a, draws), target, tolerance = 1e-8)
    rows <- c(2, 2, 1)
    expect_equal(.jeffreys_change(a, rows, draws, .study_scales(a, draws)),
                 target - target[rows], tolerance = 1e-8)
  }
})

test_that("a redundant contrast is removed only when a free effect can explain it", {
  z <- rbind(c(1, 0), c(0, 1), c(1, 1))
  v <- tcrossprod(z)
  n <- c(1, 1, -1) / sqrt(3)
  expect_equal(tcrossprod(.sampling_constraints(v)), tcrossprod(n))
  a <- list(V = v, y = c(.1, .2, .3), mv = list(kernel = list(diag(3)), expr = "1"),
            design = list(ids = "mu", terms = "intercept", matrix = matrix(1, 3)),
            priors = list(mu = prior("normal", list(0, 1)),
                          tau = prior("normal", list(0, 1), list(0, Inf))))
  # n'y = 0. Integrating a free intercept gives positive limiting variance.
  expect_false(.improper_redundancy(a))
  expect_true(.improper_redundancy(a, list(weights = c(mu = 1), value = 0)))
})
