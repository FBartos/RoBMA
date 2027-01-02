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

test_that("cluster selection averages powered row densities over the effect of the cluster", {
  point <- function(x) prior("point", list(x))
  y <- c(.25, -.07, .19)
  se <- c(.1,.23,.25)
  powers <- c(2,.5,1.5)
  f <- bselmodel(yi = y, sei = se, cluster = rep(1,3), weights = powers, measure = "SMD",
    bias_exempt = c(FALSE, TRUE, FALSE), prior_effect = point(.1), prior_heterogeneity = point(.25),
    prior_heterogeneity_allocation = point(.4), effect_direction = "positive",
    prior_bias = prior_weightfunction(steps = .05, weights = wf_fixed(c(1,.3))),
    chains = 1L, sample = 5L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  conditional <- function(z) {
    mu <- .1 + .25 * sqrt(.4) * z
    obs_sd <- sqrt(se^2 + .25^2 * .6)
    limit <- se * qnorm(.95)
    ratio <- ifelse(y > limit, 1, .3) / (.3 + .7 * pnorm(mu - limit, sd = obs_sd))
    ratio[2L] <- 1
    prod((dnorm(y, mu, obs_sd) * ratio)^powers)
  }
  density <- function(z) dnorm(z) * vapply(z, conditional, 0)
  reference <- integrate(density, -10, 10, rel.tol = 1e-9)$value
  expect_lt(max(abs(log_lik(f, unit = "cluster")[, 1L] - log(reference))), 1e-5)
})

.cluster_selection_fit <- function(model, rho = .4, groups = c(1,1,2,2), weights = c(1, .7)) {
  d <- data.frame(y = c(.45, .05, -.13, .12), se = rep(.2, 4L),
                  block = c(1,2,1,2), grouping = groups)
  point <- function(x) prior("point", list(x))
  bselmodel(yi = y, sei = se, cluster = grouping, data = d, measure = "SMD", effect_direction = "positive",
    prior_effect = point(.05), prior_heterogeneity = point(.15), prior_heterogeneity_allocation = point(rho),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(weights), model = model),
    chains = 1L, sample = 4L, burnin = 5L, adapt = 0L, seed = 43L,
    convergence_checks = NULL, silent = TRUE)
}

test_that("a best rule beyond the deleted cluster caps ranks at the observed sibling", {
  fit <- .cluster_selection_fit(selection_model(weight_rule = "best", group = "block"))
  a <- .analysis(fit)
  mu <- .selection_frame(a, a$draws, .location(a), .tau_draws(a))$mean[, c(1L, 3L)]
  out <- log_lik(fit, unit = "cluster")
  sd <- sqrt(.2^2 + .6*.15^2)
  z <- seq(-8, 8, by = .01)
  for (i in seq_len(nrow(out))) for (j in 1:2) {
    rows <- which(a$cluster == j)
    # The effect of the deleted cluster is averaged, the other keeps its sampled value.
    deleted <- .05 + sqrt(.4)*.15*z
    low <- pnorm(qnorm(.975)*.2, deleted, sd)
    other <- pnorm(qnorm(.975)*.2, mu[i, 3 - j], sd)
    published <- 1 - .3*low*other
    density <- dnorm(a$y[rows[1]], deleted, sd) * dnorm(a$y[rows[2]], deleted, sd)
    # Row one wins the first publication event even when its sibling
    # in the second cluster is deleted. Only the second event then tilts.
    first <- if (j == 1) 1 - .3*low else 1
    expected <- log(sum(dnorm(z)*density*.7/published^2) / sum(dnorm(z)*first*(1 - .3*low)/published^2))
    expect_lt(abs(out[i,j] - expected), 1e-5)
  }
})

test_that("cluster scores integrate the shared Normal effect before publication", {
  fit <- .cluster_selection_fit(selection_model(other_random_effects = "integrate"))
  a <- .analysis(fit)
  out <- log_lik(fit, unit = "cluster")
  for (j in 1:2) {
    y <- a$y[a$cluster == j]
    sd <- sqrt(.2^2 + .6 * .15^2)
    mean <- function(z) .05 + z * sqrt(.4)*.15
    threshold <- .2 * qnorm(.975)
    density <- integrate(function(z) dnorm(z)*dnorm(y[1], mean(z), sd)*dnorm(y[2], mean(z), sd),
                         -Inf, Inf, rel.tol = 1e-9)$value
    mass <- integrate(function(z) dnorm(z)*(1 - .3*pnorm(threshold, mean(z), sd))^2,
                      -Inf, Inf, rel.tol = 1e-9)$value
    expected <- log(density/mass) + sum(y < threshold)*log(.7)
    expect_lt(max(abs(out[,j] - expected)), 1e-5)
  }
})

test_that("a sampling-conditioned shared effect resolves a deterministic conditional residual", {
  # Effects of single estimates on which publication is conditioned belong to their errors.
  for (rho in c(1, .5)) {
  fit <- .cluster_selection_fit(selection_model(estimate_random_effects = "condition", other_random_effects = "integrate",
    known_sampling_variance = "condition"), rho = rho)
  shared <- .15 * sqrt(rho)
  error <- sqrt(.2^2 + .15^2 * (1 - rho))
  a <- .analysis(fit)
  y <- a$y[1:2]
  upper <- .2 * qnorm(.975)
  weight <- function(y) ifelse(y > upper, 1, .7)
  norm <- function(e1, e2) {
    p1 <- pnorm(.05 + e1 - upper, sd = shared)
    p2 <- pnorm(.05 + e2 - upper, sd = shared)
    .49 + .21*(p1+p2) + .09*pmin(p1,p2)
  }
  # The observed other row and its retained sampling error determine
  # the shared effect. The held-out error has a tilted Gaussian law.
  frame <- .selection_frame(a, a$draws, .location(a), .tau_draws(a))
  e2 <- frame$sampled_error[1, 2] + frame$retained_blocks$estimate[1, 2]
  fixed <- y[2] - e2
  integrand <- function(e) dnorm(e, 0, error) * weight(fixed + e) / norm(e, e2)
  knots <- sort(unique(c(-Inf, e2, upper - fixed, y[1]-fixed, Inf)))
  moment <- function(k, end = Inf) {
    intervals <- knots[knots <= end]
    sum(vapply(seq_len(length(intervals)-1L), function(i) {
      integrate(function(e) (fixed + e)^k * integrand(e),
                intervals[i], intervals[i+1L], rel.tol=1e-8)$value
    }, 0))
  }
  value <- moment(0)
  mean <- moment(1)/value
  expected <- c(log(integrand(y[1] - fixed)/value), moment(0, y[1]-fixed)/value,
                mean, moment(2)/value - mean^2)
  deletion <- .sampling_deletion(a, frame)
  observed <- c(deletion$log_score[1,1], deletion$cdf[1,1], deletion$mean[1,1], deletion$variance[1,1])
  expect_lt(max(abs(expected - observed)), 1e-5)

  # For the whole cluster, U | y is Normal under the unselected model.
  # Integrate the reciprocal normalizer over that one-dimensional law.
  v <- 1/(1/shared^2 + 2/error^2)
  m <- v*sum(y - .05)/error^2
  correction <- integrate(function(u) dnorm(u, m, sqrt(v))/norm(y[1] - .05 - u, y[2] - .05 - u),
                          -Inf, Inf, rel.tol = 1e-9)
  density <- dnorm((sum(y)-.1)/sqrt(2), sd = sqrt(error^2 + 2*shared^2)) * dnorm(diff(y)/sqrt(2), sd = error)
  truth <- log(density * prod(weight(y)) * correction$value)
  expect_lt(max(abs(log_lik(fit, unit = "cluster")[,1] - truth)), 1e-5)
  }
})

test_that("a cluster deleting part of a best event integrates only the deleted errors", {
  fit <- .cluster_selection_fit(selection_model(known_sampling_variance = "condition",
    weight_rule = "best", group = "block"), rho = 0)
  a <- .analysis(fit)
  frame <- .selection_frame(a, a$draws, .location(a), .tau_draws(a))
  threshold <- .2 * qnorm(.975)
  contribution <- function(i) {
    j <- i + 2L
    below <- function(e) pnorm(threshold - .05 - e, sd = .15)
    norm <- function(e) 1 - .3 * below(e) * below(frame$sampled_error[1, j])
    cap <- as.numeric(a$y[j] <= threshold)
    den <- integrate(function(e) dnorm(e, 0, .2) * (1 - .3*cap*below(e))/norm(e),
                     -Inf, Inf, rel.tol = 1e-9)$value
    m <- (a$y[i]-.05)*.2^2/.25^2
    num <- integrate(function(e) dnorm(e, m, .2*.15/.25)/norm(e), -Inf, Inf, rel.tol = 1e-9)$value
    log(dnorm(a$y[i], .05, .25) * (1 - .3*cap*(a$y[i] <= threshold)) * num/den)
  }
  truth <- vapply(1:2, contribution, 0)
  expect_lt(abs(log_lik(fit, unit = "cluster")[1,1] - sum(truth)), 1e-5)
  expect_lt(max(abs(log_lik(fit)[1,1:2] - truth)), 1e-5)
})

test_that("a multirow best event integrates sampled errors using the fitted budget", {
  fit <- .cluster_selection_fit(selection_model(known_sampling_variance = "condition",
    weight_rule = "best"), rho = 0, groups = c(1,1,1,2))
  y <- .analysis(fit)$y[1:3]
  threshold <- .2 * qnorm(.975)
  # A = 1 - .3*prod(F_i) under the best rule. Its reciprocal has a
  # convergent geometric expansion with a remainder below 2e-10 here.
  term <- function(k) {
    integral <- function(value) {
      m <- .2^2/.25^2 * (value - .05)
      integrate(function(e) dnorm(e, m, .2*.15/.25) * pnorm(threshold - .05 - e, sd = .15)^k,
                -Inf, Inf, rel.tol = 1e-8)$value
    }
    .3^k * prod(vapply(y, integral, 0))
  }
  truth <- sum(dnorm(y, .05, .25, log = TRUE)) + log(sum(vapply(0:18, term, 0)))
  set.seed(74)
  before <- .Random.seed
  score <- log_lik(fit, unit = "cluster")
  expect_identical(before, .Random.seed)
  expect_lt(max(abs(score[,1] - truth)), .01)
  control <- set_selection_likelihood_control(points_per_scramble = 4L, max_points_per_scramble = 4L,
                                              scrambles = 2L, relative_tolerance = 1e-14)
  expect_error(.cluster_log_average(3L, rowSums, control, .cluster_designs(control)),
               class = "RoBMA_cluster_integration_error")
})

test_that("an ordinary branch averages over the effects of estimates and clusters", {
  d <- data.frame(y = c(.22, -.07, .19, .12), se = c(.1, .23, .25, .16), group = c(1,1,2,2))
  point <- function(x) prior("point", list(x))
  model <- selection_model(known_sampling_variance = "condition")
  fit <- RoBMA(yi = y, sei = se, data = d, cluster = group, measure = "SMD",
    prior_effect = point(.1), prior_heterogeneity = point(.2), prior_heterogeneity_allocation = point(.5),
    prior_effect_null = NULL, prior_heterogeneity_null = NULL, prior_bias_null = prior_none(),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .6)), model = model),
    chains = 1L, sample = 24L, burnin = 100L, adapt = 500L, seed = 61L,
    silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  ordinary <- a$bias$kind[a$draws[, "bias_indicator"]] == "none"
  expect_true(any(ordinary) && any(!ordinary))
  estimate <- log_lik(fit)
  cluster <- log_lik(fit, unit = "cluster")
  for (j in 1:2) {
    rows <- which(d$group == j)
    V <- diag(d$se[rows]^2 + .5*.2^2) + .5*.2^2
    r <- d$y[rows] - .1
    joint <- -.5 * (2*log(2*pi) + as.numeric(determinant(V)$modulus) + sum(r*solve(V,r)))
    expect_lt(max(abs(cluster[ordinary,j] - joint)), 1e-5)
    for (i in 1:2) {
      conditional <- joint - dnorm(r[3 - i], 0, sqrt(V[3 - i, 3 - i]), log = TRUE)
      expect_lt(max(abs(estimate[ordinary,rows[i]] - conditional)), 1e-5)
    }
  }
  other <- as.list.environment(a)
  other$draws <- a$draws[24:1, , drop = FALSE]
  reversed <- .selection_cluster_score(other)
  unit <- .deletion_unit(a, "cluster")
  expect_identical(.score_target(a, reversed, unit), attr(cluster, "RoBMA_target"))
})

test_that("observed publication weights use ranks and exclude exempt rows", {
  y <- c(.25, .12, -.1, .15)
  mu <- c(.05, 0, -.05, .01)
  M <- diag(c(.04, .11, .13, .08)) + .005
  args <- list(NULL, NULL, NULL, NULL, c(1, .6, .2, .6, 1),
               c(1,2,3,2,1), c(0,3,4,3), c(1, 0))
  r <- y-mu
  normal <- -.5 * (length(y)*log(2*pi) + as.numeric(determinant(M)$modulus) + sum(r*solve(M,r)))
  expect_equal(.cluster_observed_kernel(y, mu, M, args), normal + log(.2*.6*.2))
  args[[8L]][2L] <- 1
  expect_equal(.cluster_observed_kernel(y, mu, M, args), normal + log(.6))
  args[[8L]] <- c(1, 2, 0, 0, 0, 0, 0, 1, 1, 2, 2)
  expect_equal(.cluster_observed_kernel(y, mu, M, args), normal + log(.2*.6))
})

test_that("a rare crossing can control a partial best event", {
  d <- data.frame(y = c(.25, .39198), se = c(.2, .2), group = 1:2, publication = 1)
  prior_point <- function(x) prior("point", list(x))
  model <- selection_model(known_sampling_variance = "condition", weight_rule = "best", group = "publication")
  tau <- .001
  mu <- -.4
  low <- .0005
  fit <- bselmodel(yi = y, sei = se, cluster = group, data = d, measure = "SMD",
    effect_direction = "positive", prior_effect = prior_point(mu), prior_heterogeneity = prior_point(tau),
    prior_heterogeneity_allocation = prior_point(0),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, low)), model = model),
    chains = 1L, sample = 4L, burnin = 5L, adapt = 0L, seed = 43L,
    convergence_checks = NULL, silent = TRUE)
  a <- .analysis(fit)
  frame <- .selection_frame(a, a$draws, .location(a), .tau_draws(a))
  cut <- .2 * qnorm(.975)
  score <- log_lik(fit, unit = "cluster")[,1]
  for (i in seq_along(score)) {
    alpha <- pnorm(cut, frame$location[i,2], tau)
    prob <- function(e) pnorm(cut, mu+e, tau)
    mass <- function(e) 1 - (1-low) * alpha * prob(e)
    # Integrate the prior-error expectation as a constant background
    # plus a localized correction, independently of the fitted grid.
    below <- low / (1 - (1-low)*alpha)
    reference <- below * pnorm(cut-mu, sd=.2) + pnorm(cut-mu, sd=.2, lower.tail=FALSE)
    correction <- function(e) {
      f <- (1 - (1-low)*prob(e))/mass(e)
      dnorm(e, sd=.2) * (f - ifelse(e < cut-mu, below, 1))
    }
    reference <- reference + integrate(correction, cut-mu - 12*tau, cut-mu, abs.tol = 1e-14)$value +
      integrate(correction, cut-mu, cut-mu + 12*tau, abs.tol = 1e-14)$value
    variance <- .2^2 + tau^2
    m <- .2^2 * (d$y[1]-mu)/variance
    sd <- .2*tau / sqrt(variance)
    numerator <- integrate(function(z) dnorm(z)/mass(m + sd*z), -Inf, Inf, rel.tol=1e-10)$value
    exact <- dnorm(d$y[1], mu, sqrt(variance), log=TRUE) + log(low*numerator/reference)
    expect_lt(abs(score[i] - exact), 1e-5)
  }
})

test_that("a multidimensional crossing resolves the prior-error tails", {
  # The retained sibling has conditional probability 1/2 of being below
  # the publication threshold, and the observed sibling is below it.
  # For independent errors, expand the denominator geometrically. Each
  # term factors into powers of a scalar integral.
  mu <- -.4
  se <- .2
  tau <- .001
  low <- .0005
  cut <- qnorm(.975)
  center <- cut*se-mu
  coefficient <- (1-low)/2
  moment <- function(k) {
    difference <- function(e) {
      tail <- pnorm(center, e, tau)^k
      dnorm(e, sd = se) * (tail - (e < center))
    }
    pnorm(center, sd = se) +
      integrate(difference, center-12*tau, center, abs.tol = 1e-14)$value +
      integrate(difference, center, center+12*tau, abs.tol = 1e-14)$value
  }
  moments <- vapply(1:60, moment, 0)
  log_ratio <- function(z) {
    below <- apply(pnorm((center - se*z)/tau), 1L, prod)
    log1p(-(1-low)*below) - log1p(-coefficient*below)
  }
  for (dimension in 2:3) {
    truth <- log1p(-sum(coefficient^(1:60) * moments^dimension))
    for (tolerance in c(.005, .001)) {
      control <- set_selection_likelihood_control(relative_tolerance = tolerance)
      value <- .cluster_prior_average(log_ratio, rep(mu, dimension), rep(se, dimension),
        rep(tau^2, dimension), c(Inf, cut, -Inf), control, .cluster_designs(control))
      expect_lt(abs(value - truth), tolerance)
      if (dimension == 2L) expect_lt(abs(value - truth), 1e-5)
    }
  }
})
