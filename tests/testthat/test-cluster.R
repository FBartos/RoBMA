test_that("a count cluster shares one new effect and integrates whole powered pairs", {
  d <- data.frame(a = c(2, 3, 5), b = c(3, 2, 4), w = c(.6, 2, 1), g = c("b", "b", "a"))
  point <- function(x) prior("point", list(x))
  for (kind in c("OR", "IRR")) {
    arms <- if (kind == "OR") {
      list(ai = d$a, ci = d$b, n1i = rep(6,3), n2i = rep(8,3), prior_baserate = point(.3))
    } else list(x1i = d$a, x2i = d$b, t1i = rep(6,3), t2i = rep(8,3), prior_lograte = point(log(.3)))
    f <- do.call(brma.glmm, c(arms, list(measure = kind, cluster = d$g, weights = d$w,
      prior_effect = point(.2), prior_heterogeneity = point(.45), prior_heterogeneity_allocation = point(1),
      chains = 1L, sample = 8L, burnin = 5L, adapt = 0L, seed = 41L, convergence_checks = NULL, silent = TRUE)))
    ll <- log_lik(f, unit = "cluster")
    part <- function(i) {
      integral <- integrate(function(z) {
        half <- (.2 + .45 * z) / 2
        prob <- function(j) {
          pair <- if (kind == "OR") {
            dbinom(d$a[j], 6, plogis(qlogis(.3) + half)) * dbinom(d$b[j], 8, plogis(qlogis(.3) - half))
          } else dpois(d$a[j], 6*.3*exp(half)) * dpois(d$b[j], 8*.3*exp(-half))
          pair^d$w[j]
        }
        dnorm(z) * Reduce("*", lapply(i, prob))
      }, -10, 10, abs.tol = 1e-16, rel.tol = 1e-9)
      log(integral$value)
    }
    expect_equal(attr(ll, "retained_context"), "new_cluster")
    expect_equal(dim(ll), c(8L,2L))
    expect_lt(max(abs(sweep(ll, 2L, c(part(1:2), part(3)), "-"))), 1e-5)
    expect_gt(abs(part(1:2) - part(1) - part(2)), .001)
  }
})

test_that("cluster selection integrates each normalized row at the same context", {
  point <- function(x) prior("point", list(x))
  y <- c(.25, -.07, .19)
  se <- c(.1,.23,.25)
  powers <- c(2,.5,1.5)
  f <- bselmodel(yi = y, sei = se, cluster = rep(1,3), weights = powers, measure = "SMD",
    bias_exempt = c(FALSE, TRUE, FALSE), prior_effect = point(.1), prior_heterogeneity = point(.25),
    prior_heterogeneity_allocation = point(.4), effect_direction = "positive",
    prior_bias = prior_weightfunction(steps = .05, weights = wf_fixed(c(1,.3))),
    chains = 1L, sample = 5L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  density <- function(z) {
    mu <- .1 + .25 * sqrt(.4) * z
    obs_sd <- sqrt(se^2 + .25^2 * .6)
    limit <- se * qnorm(.95)
    ratio <- ifelse(y > limit, 1, .3) / (.3 + .7 * pnorm(mu - limit, sd = obs_sd))
    ratio[2L] <- 1
    dnorm(z) * prod((dnorm(y, mu, obs_sd) * ratio)^powers)
  }
  reference <- integrate(Vectorize(density), -10, 10, rel.tol = 1e-9)$value
  expect_lt(max(abs(log_lik(f, unit = "cluster") - log(reference))), 1e-5)
})
