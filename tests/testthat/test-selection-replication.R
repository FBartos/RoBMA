test_that("conditioned replication draws its correlated sampling error once", {
  d <- data.frame(id = factor(1:10), y = rep(.1,10))
  V <- diag(.05,10) + .0125
  fit <- bselmodel.mv(yi = y, V = V, random = ~1 | id, data = d, measure = "SMD",
    prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1,.1)),
      model = selection_model(known_sampling_variance = "condition")),
    effect_direction = "positive", chains = 1L, adapt = 500L, burnin = 100L, sample = 30L,
    seed = 1L, silent = TRUE, convergence_checks = NULL)
  set.seed(443)
  retained <- predict(fit, type = "response", conditioning_depth = "estimate", bias_adjusted = FALSE)
  set.seed(443)
  ordinary <- predict(fit, type = "response", conditioning_depth = "estimate", bias_adjusted = TRUE)
  expect_equal(as.matrix(retained), as.matrix(ordinary), tolerance = 1e-5)
})

test_that("retained errors can connect new publication groups while integrated errors cannot", {
  d <- data.frame(id = 1:4, pub = c(1L,1L,2L,2L), y = c(.5,.1,.4,.2))
  V <- diag(.04,4)
  V[1,2] <- V[2,1] <- V[3,4] <- V[4,3] <- .01
  crossed <- diag(.036,4) + .004
  new <- data.frame(id = 5:8, pub = c("a","a","b","b"))
  for (sampling in c("condition","integrate")) {
    plan <- selection_model(known_sampling_variance = sampling, weight_rule = "best", group = "pub")
    fit <- bselmodel.mv(yi = y, V = V, random = ~1 | id, data = d, measure = "SMD",
      prior_effect = prior("point", list(.2)), prior_heterogeneity = prior("point", list(.2)),
      prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1,.2)), model = plan),
      effect_direction = "positive", chains = 1L, adapt = 500L, burnin = 100L, sample = 30L,
      seed = 1L, silent = TRUE, convergence_checks = NULL)
    replicate_event <- function() predict(fit, type = "response", newdata = new, V_new = crossed,
                                           bias_adjusted = FALSE, new_groups = 5:8)
    if (sampling == "integrate") {
      expect_error(replicate_event(), "crosses the new publication groups")
    } else {
      set.seed(680)
      out <- replicate_event()
      expect_true(all(is.finite(out)))
      a <- .analysis(fit)
      context <- .prediction_context(a, new, "response", FALSE, crossed)
      target <- .selection_for_prediction(a, context)
      expect_length(target$selection$partition, 1L)
      expect_identical(target$selection$publication_groups, c(1L,1L,2L,2L))
      expect_equal(target$selection$known, crossed)
    }
  }
})

test_that("a retained sampling error preserves finite tails and large-offset variance", {
  for (location in c(1e8, 0)) {
    se <- .5
    tau <- .1
    y <- if (location > 0) location + c(.1, -.2, .3, -.1) else c(4.6, -4.6, .1, -.1)
    fit <- bselmodel(yi = y, sei = rep(se,4), measure = "GEN",
      prior_effect = prior("point", list(location)),
      prior_heterogeneity = prior("point", list(tau)),
      prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1,.2)),
        model = selection_model(known_sampling_variance = "condition")),
      effect_direction = "positive", chains = 1L, sample = 20L, adapt = 500L,
      burnin = 100L, seed = 1L, silent = TRUE, convergence_checks = NULL)
    a <- .analysis(fit)
    moments <- .loo_predictive_normal(a)
    student <- .studentized(a, matrix(1/20,20L,4L))
    expect_true(all(is.finite(student$z)))
    if (location > 0) {
      selected <- .selected_moments(a, list(mean = matrix(location, 20L, 4L),
                                             variance = matrix(se^2, 20L, 4L)))
      expect_lt(max(abs(selected$variance - se^2)), 1e-5)
      expect_lt(max(abs(student$se^2 - (tau^2 + se^2))), 1e-5)
      expect_lt(max(abs(student$z - (y - location)/sqrt(tau^2 + se^2))), 1e-5)
    } else {
      # Independent integration over Gaussian errors evaluates each rare
      # tail directly, avoiding subtraction from the opposite CDF.
      threshold <- stats::qnorm(.975) * se
      for (j in 1:2) {
        reference <- stats::integrate(function(t) {
          normalizer <- .2 + .8*stats::pnorm(se*t - threshold, sd = tau)
          probability <- stats::pnorm(y[j], se*t, tau, lower.tail = j == 2L)
          stats::dnorm(t) * probability * (if (j == 2L) .2 else 1) / normalizer
        }, -Inf, Inf, rel.tol = 1e-8, abs.tol = 1e-30)$value
        expect_equal(student$z[j], stats::qnorm(reference, lower.tail = j == 2L), tolerance = 1e-5)
      }
    }
  }
})
test_that("a large constant cancels from the publication normalizer before exponentiation", {
  normalizer <- function(e) log(.3 + .7 * stats::pnorm(e))
  run <- function(value, variance) .selection_error_integral(.2, .04, variance, c(Inf, .3, -Inf), c(1, .2),
    function(e) normalizer(e) + value)
  for (variance in c(.01, 0)) {
    expect_equal(run(-850, variance), run(0, variance), tolerance = 1e-5)
  }
})

test_that("a narrow best-event transition survives score-only and full quadrature", {
  se <- .2
  tau <- .0003
  w <- .0005
  center <- -.4
  y <- .25
  edge <- stats::qnorm(.975)*se - center
  # The retained sibling is a nonsignificant outcome with conditional
  # success probability 1/2. Under best selection its chance of a hit
  # enters the normalizer even when the candidate outcome misses.
  normalizer <- function(e) 1 - .5*(1-w)*stats::pnorm(edge - e, sd = tau)
  log_norm <- function(e) log(normalizer(e))
  run <- function(score) .selection_error_integral(y-center, se^2, tau^2,
    c(Inf,edge,-Inf), c(1,w), log_norm, score_only = score)
  p <- stats::pnorm(edge, sd = se)
  low <- w/((1+w)/2)
  # Integrate only the departure from the limiting step, on the much
  # narrower innovation scale. Beyond 12 innovation SDs the departure
  # is less than machine precision.
  adjustment <- function(t) {
    e <- edge + tau*t
    ratio <- (w + (1-w)*stats::pnorm(t))/normalizer(e)
    (ratio - ifelse(t < 0, low, 1)) * tau * stats::dnorm(e, sd = se)
  }
  den <- p*low + (1-p) + stats::integrate(adjustment,-12,0,rel.tol=1e-9)$value +
    stats::integrate(adjustment,0,12,rel.tol=1e-9)$value
  given <- se^2 * (y-center)/(se^2+tau^2)
  sd <- tau * se / sqrt(se^2+tau^2)
  num <- stats::integrate(function(z) stats::dnorm(z)/normalizer(given + sd*z),
                          -Inf, Inf, rel.tol=1e-9)$value
  expected <- log(num/den)
  expect_lt(abs(run(TRUE)[1L] - expected), 1e-5)
  expect_lt(abs(run(FALSE)[1L] - expected), 1e-5)
})

test_that("a mixed product event cancels only its positive deterministic factors", {
  bias <- list(kind = "selection", cuts = c(0,.5,1), z = c(Inf,0,-Inf),
               sign = 1, direct = .5, reflected = numeric())
  fixed <- rep(-1, 10L)
  mu <- c(fixed, 0)
  V <- diag(c(rep(0,10L),1))
  simulate <- function(w) .publication_product(mu, V, rep(1,11L), bias, c(1,w), rep(TRUE,11L), 1L)
  set.seed(613)
  result <- simulate(.01)
  set.seed(613)
  scalar <- .publication_product(0, matrix(1), 1, bias, c(1,.01), TRUE, 1L)
  expect_equal(result, c(fixed,scalar))
  expect_error(simulate(0), class = "RoBMA_publication_rng_error")
})

test_that("a deep normalizer transition is resolved on each integration interval", {
  # The joint event probability is the product of 160 equal factors.
  # Each factor lies in [.005,1], so their product may be below the
  # smallest positive double. Remove the common power of .005 exactly
  # for the independent one-dimensional reference.
  weight <- .005
  n <- 160
  sd <- .05
  cutoff <- .2
  y <- .5
  wall <- c(Inf, cutoff, -Inf)
  log_normalizer <- function(e) {
    n * .selection_step(e, sd, wall, c(1, weight), mass_only = TRUE)
  }
  calculate <- function(score) .selection_error_integral(y, 1, sd^2, wall, c(1, weight),
                                                          log_normalizer, score_only = score)
  ratio <- function(t) log1p((1-weight)/weight * stats::pnorm(t-cutoff, sd = sd))
  integrate <- function(f) {
    cuts <- c(-Inf, -1, -.2, 0, .1, .2, .3, .5, 1, Inf)
    sum(vapply(seq_len(length(cuts)-1L), function(j) {
      stats::integrate(f, cuts[j], cuts[j+1L], rel.tol = 1e-10, abs.tol = 1e-45)$value
    }, numeric(1L)))
  }
  density <- function(t) exp(-n*ratio(t)) * stats::dnorm(t)
  mass <- function(t) weight * exp(ratio(t))
  increment <- function(t) sd * (1-weight) * stats::dnorm((cutoff-t)/sd)
  prior <- integrate(function(t) density(t)*mass(t))
  posterior <- integrate(function(t) {
    exp(-n*ratio(t)) * stats::dnorm(t, y/(1+sd^2), sd/sqrt(1+sd^2))
  })
  mean <- integrate(function(t) density(t) * (t*mass(t) + increment(t))) / prior
  second <- integrate(function(t) {
    density(t) * ((t^2 + sd^2)*mass(t) + (t + cutoff)*increment(t))
  }) / prior
  upper <- integrate(function(t) density(t)*stats::pnorm(y, t, sd, lower.tail = FALSE)) / prior
  expected <- c(log(posterior/prior), mean, second - mean^2, log1p(-upper), log(upper))
  expect_lt(max(abs(calculate(FALSE) - expected)), 1e-5)
  expect_lt(abs(calculate(TRUE)[1L] - expected[1L]), 1e-5)
})

test_that("the cluster probability transform keeps both rounded endpoint tails finite", {
  control <- list(points_per_scramble = 2L, max_points_per_scramble = 2L,
                  scrambles = 2L, relative_tolerance = .001)
  grid <- stats::pnorm(.selection_knots(numeric(), 0))
  proposal <- .5 * grid + .5 * seq(0, 1, length.out = length(grid))
  slopes <- diff(grid)/diff(proposal)
  for (z in c(-40, 9, 40)) {
    design <- function(d, points) matrix(z, points * control$scrambles, d)
    nodes <- NULL
    log_ratio <- function(x) {
      nodes <<- x[, 1L]
      numeric(nrow(x))
    }
    value <- .cluster_prior_average(log_ratio, 0, 1, 0, numeric(), control, design)
    slope <- if (z < 0) slopes[1L] else slopes[length(slopes)]
    target <- log(slope) + stats::pnorm(-abs(z), log.p = TRUE)
    expect_equal(value, log(slope), tolerance = 1e-5)
    expect_true(all(is.finite(nodes)))
    expect_lt(max(abs(stats::pnorm(nodes, lower.tail = z < 0, log.p = TRUE) - target)), 1e-5)
  }
})