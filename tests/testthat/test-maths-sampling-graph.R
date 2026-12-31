test_that("cluster scores and fresh moments agree with direct prior integration", {
  y <- c(.23, -.15, .41)
  se <- c(.18, .24, .33)
  w <- c(.55, 1.8, 1.2)
  a <- brma(yi = y, sei = se, weights = w, cluster = c(1, 1, 1),
            measure = "GEN", only_priors = TRUE,
            prior_effect = prior("normal", list(0, .4)),
            prior_heterogeneity = prior("normal", list(0, .3), list(0, Inf)))$analysis
  draws <- cbind(mu_intercept = .12, tau = .35, rho = .4)
  m <- function(g) .12 + .35 * sqrt(.4) * g
  v <- se^2 + .35^2 * .6
  average <- function(rows, h = function(g) 1) {
    integrate(function(g) {
      f <- lapply(rows, function(i) dnorm(y[i], m(g), sqrt(v[i]))^w[i])
      dnorm(g) * Reduce("*", f) * h(g)
    }, -Inf, Inf, rel.tol = 1e-10)$value
  }
  joint <- average(1:3)
  expect_equal(as.numeric(.cluster_terms(a, "cluster", TRUE, draws)), log(joint), tolerance = 1e-9)
  est <- .cluster_terms(a, "estimate", TRUE, draws)
  pred <- .cluster_terms(a, "estimate", FALSE, draws)
  for (i in 1:3) {
    keep <- (1:3)[-i]
    mass <- average(keep)
    center <- average(keep, m) / mass
    variance <- average(keep, function(g) v[i] + (m(g) - center)^2) / mass
    expect_equal(est[[1, i]], log(joint / mass), tolerance = 1e-9)
    expect_equal(pred$mean[[1, i]], center, tolerance = 1e-9)
    expect_equal(pred$variance[[1, i]], variance, tolerance = 1e-9)
  }
})

test_that("one gate for two slopes averages two observation-space densities", {
  y <- c(.26, -.12, .39)
  se <- c(.1, .2, .15)
  X <- cbind(i = 1, a = c(0, 1, 0), b = c(1, 0, 1))
  point <- function(x) prior("point", list(x))
  model <- list(priors = list(i = point(.1), a = prior("normal", list(.2, .4)),
                              b = prior("normal", list(-.1, .3)), tau = point(.17)),
                nulls = list(a = point(0), b = point(0)),
                groups = c(a = "term", b = "term"), gates = list(term = TRUE),
                inclusion = c(term = .35), modifiers = list(b = 1.5))
  analysis <- list(y = y, se = se, design = list(ids = colnames(X), matrix = X),
                   fit = list(model = model))
  density <- function(on) {
    means <- c(.1, .2 * on, -.15 * on)
    cov <- diag(se^2 + .17^2) + X %*% diag(c(0, .4^2, .45^2) * on) %*% t(X)
    r <- y - drop(X %*% means)
    exp(-sum(r * solve(cov, r)) / 2) / sqrt((2 * pi)^3 * det(cov))
  }
  target <- .35 * density(TRUE) + .65 * density(FALSE)
  expect_equal(.log_evidence(analysis), log(target), tolerance = 1e-11)
})

test_that("descriptive corrections leave both arms of the Poisson score raw", {
  data <- list(x1i = 0, x2i = 3, t1i = 7, t2i = 5)
  a <- .count_data(function(key) data[[key]], "IRR")
  expect_equal(a$y, log((.5 / 7) / (3.5 / 5)))
  expect_equal(a$se, sqrt(1 / .5 + 1 / 3.5))
  a$weights <- .65
  a$midpoint <- prior("normal", list(-1.3, .45))
  # Integrate the positive rate itself under the induced lognormal law.
  at_rate <- function(rate) {
    inner <- function(z) {
      ratio <- exp(.27 + .34 * z)
      p <- dpois(0, 7 * rate * sqrt(ratio)) * dpois(3, 5 * rate / sqrt(ratio))
      dnorm(z) * p
    }
    dlnorm(rate, -1.3, .45) * integrate(inner, -10, 10, abs.tol = 1e-11)$value
  }
  direct <- integrate(function(x) vapply(x, at_rate, 0), 0, Inf, abs.tol = 1e-10)$value
  score <- .pair_marginal(a, matrix(.27), matrix(.34))
  expect_lt(abs(score[1, 1] - .65 * log(direct)), 3e-6)
})

test_that("the joint binomial factor uses one sampled midpoint and the raw cells", {
  data <- list(ai = 2, bi = 4, ci = 0, di = 8)
  a <- .count_data(function(key) data[[key]], "OR")
  expect_equal(a$y, log(2.5 * 8.5 / (4.5 * .5)))
  expect_equal(a$se, sqrt(sum(1 / c(2.5, 4.5, .5, 8.5))))
  a$multilevel <- FALSE
  a$weights <- 1.3
  a$latent <- list(indices = list(theta = 1L, pi = 2L), laws = list(z = NULL, p = NULL))
  draws <- cbind(z = -.4, p = .25)
  odds <- (.25 / .75) * exp(c(1, -1) * (.5 - .3 * .4) / 2)
  mass <- choose(6, 2) * odds[1]^2 / ((1 + odds[1])^6 * (1 + odds[2])^8)
  a$midpoint <- prior("beta", list(2, 3))
  # One repetition is sampled. The other .3 repetitions are integrated.
  other <- .pair_marginal(replace(a, "weights", list(NULL)), matrix(.5), matrix(.3))
  ll <- .pair_log_rows(a, draws, matrix(.5), matrix(.3))
  expect_lt(abs(as.numeric(ll) - log(mass) - .3 * as.numeric(other)), 1e-6)
})

test_that("a whitened random intercept recovers the original joint density", {
  d <- data.frame(y = c(.2, -.1, .34), study = c(1, 1, 2))
  V <- diag(c(.04, .09, .05))
  V[1, 2] <- V[2, 1] <- .012
  a <- brma.mv(yi = y, V = V, random = ~1 | study, data = d, measure = "SMD",
               known_v_parameterization = "whitened", only_priors = TRUE,
               prior_heterogeneity = prior("point", list(.25)),
               prior_effect = prior("normal", list(0, .5)))$analysis
  graph <- .multivariate_graph(a)$data
  M <- V + .25^2 * outer(d$study, d$study, "==")
  r <- d$y - .12
  target <- -.5 * (3 * log(2 * pi) + log(det(M)) + sum(r * solve(M, r)))
  z <- graph$rotated - drop(graph$rotate %*% rep(.12, 3))
  white <- sum(dnorm(z, 0, sqrt(1 + .25^2 * graph$genEig), log = TRUE))
  expect_equal(white + log(abs(det(graph$rotate))), target, tolerance = 1e-11)
})
