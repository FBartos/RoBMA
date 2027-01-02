# Two equal-SE estimates with correlated sampling errors. A common
# standard Normal lets us evaluate the joint reporting probability by
# one-dimensional quadrature, independently of the JAGS distribution.
.corrected_fixture <- function() {
  data.frame(y = c(.52, -.04), id = 1:2)
}

.corrected_cache_policy <- function(method = "slice.coarse", threshold = 0, bytes = 2^20,
                                    probability = character()) {
  # Deliberately wide mean cells create observable exact rejections.
  RoBMA.options(selection.sampler = method, sampler.joint = "off",
    selection.coarse_grid = c(mean = 4, variance = .3, log_weight = .15),
    selection.coarse_min_acceptance = threshold, selection.coarse_max_rules = 3L,
    selection.cache_max_bytes = bytes, sampler.probabilities = probability)
}

.corrected_pair <- function(samples = 1500L, chains = 2L) {
  d <- .corrected_fixture()
  V <- matrix(c(.04,.01,.01,.04), 2L)
  bselmodel.mv(yi = y, V = V, random = ~1 | id, data = d, measure = "SMD",
    prior_effect = prior("normal", list(0, .35)), prior_heterogeneity = prior("point", list(.12)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1,.15))), effect_direction = "positive",
    chains = chains, sample = samples, adapt = 250L, burnin = 0L, thin = 1L, seed = 421L,
    silent = TRUE, convergence_checks = NULL, parallel = FALSE)
}

.pair_likelihood <- function(mu) {
  cutoff <- stats::qnorm(.975) * .2
  marginal <- .04 + .12^2
  shared <- .01
  normalizer <- vapply(mu, function(theta) {
    stats::integrate(function(z) {
      p <- stats::pnorm(theta + sqrt(shared)*z - cutoff, sd = sqrt(marginal - shared))
      stats::dnorm(z) * (.15 + .85*p)^2
    }, -Inf, Inf, rel.tol = 1e-9)$value
  }, numeric(1L))
  # Only the sample mean depends on the common location. Its Gaussian
  # variance includes the off-diagonal covariance. The realized
  # publication weights are constant in mu and cancel from the ratios.
  stats::dnorm(mean(.corrected_fixture()$y), mu, sqrt((marginal + shared)/2)) / normalizer
}

.pair_target <- function() {
  moments <- vapply(0:2, function(power) {
    stats::integrate(function(mu) {
      mu^power * stats::dnorm(mu, 0, .35) * .pair_likelihood(mu)
    }, -Inf, Inf, rel.tol = 1e-8)$value
  }, numeric(1L))
  moments[2:3] / moments[1L]
}

.pair_diagnostic <- function(fit) {
  a <- .analysis(fit)
  x <- a$draws[, "mu_intercept"]
  moments <- cbind(x, x^2)
  # Equal-sized batches stay within chains for these draw counts.
  batch <- rep(seq_len(nrow(moments) / 50L), each = 50L)
  averages <- rowsum(moments, batch) / 50L
  list(mean = colMeans(moments), mcse = apply(averages, 2L, stats::sd) / sqrt(nrow(averages)))
}

test_that("corrected, ordinary and fallback transitions target the normalized pair likelihood", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  target <- .pair_target()
  # A unit normalizer would give this conjugate posterior mean. It is
  # well separated from the normalized target and the Monte Carlo limits.
  raw_variance <- (.04 + .12^2 + .01)/2
  ignored <- mean(.corrected_fixture()$y) * .35^2/(.35^2 + raw_variance)
  expect_gt(abs(target[1L] - ignored), .1)
  for (policy in c("corrected", "ordinary", "fallback")) {
    .corrected_cache_policy(method = if (policy == "ordinary") "jags.default" else "slice.coarse",
                            threshold = if (policy == "fallback") 1 else 0)
    fit <- .corrected_pair()
    a <- .analysis(fit)
    execution <- a$fit$execution
    summary <- .pair_diagnostic(fit)
    expect_lt(summary$mcse[1L], .012)
    expect_lt(summary$mcse[2L], .004)
    expect_true(all(abs(summary$mean - target) < 5*summary$mcse + .0005))
    info <- selection_sampler_info(fit = fit)
    assigned <- attr(info, "assignments")
    if (policy == "ordinary") {
      expect_identical(attr(info, "effective"), "jags.default")
      expect_false(any(startsWith(names(assigned), "RoBMA::")))
      expect_equal(info$sampling_proposed, 0)
      expect_equal(selection_cache_info(component = "coarse")$misses, 0)
      next
    }
    expect_identical(names(assigned), "RoBMA::CorrectedSlice")
    expect_true(info$complete)
    expect_equal(info$samplers, 2L)
    counters <- attr(info, "details")
    counters <- counters[order(counters$chain), , drop = FALSE]
    expect_equal(counters$chain, 1:2)
    expect_true(all(counters$method == "CorrectedSlice"))
    expect_equal(info$sampling_proposed, sum(counters$proposed))
    expect_equal(info$sampling_accepted, sum(counters$accepted))
    expect_equal(info$sampling_judged, sum(counters$accepted), tolerance = 1e-5)
    if (policy == "fallback") {
      expect_equal(info$fallback_samplers, 2L)
      expect_equal(info$fallback_low_acceptance, 2L)
      expect_true(is.na(info$acceptance_rate))
      expect_true(all(counters[, "warm"] == 50))
      expect_true(all(counters[, "warm_accepted"] < counters[, "warm"]))
      expect_true(all(counters[, "fallback"] == 1))
      expect_true(all(counters[, "proposed"] == 0))
      expect_true(all(counters[, "exact"] >= execution$sample))
      next
    }
    expect_true(all(counters[, "fallback"] == 0))
    expect_true(all(counters[, "proposed"] == execution$sample))
    expect_true(all(counters[, "accepted"] > 0 & counters[, "accepted"] < execution$sample))
    expect_equal(info$fallback_samplers, 0L)
    rates <- counters$accepted / counters$proposed
    expect_equal(info$acceptance_rate, mean(rates), tolerance = 1e-5)
    expect_equal(info$min_sampler_rate, min(rates), tolerance = 1e-5)
    node <- assigned[[1L]]
    for (chain in seq_len(nrow(counters))) {
      x <- a$draws[a$chain == chain, "mu_intercept"]
      rejected <- counters[chain, "proposed"] - counters[chain, "accepted"]
      # For a continuous scalar slice every rejection repeats the old
      # state. Only the first transition lacks its preceding saved value.
      expect_true((rejected - sum(diff(x) == 0)) %in% 0:1)
      expect_equal(unname(x[length(x)]), as.numeric(execution$end_state[[chain]][[node]]), tolerance = 0)
    }
    expect_equal(as.numeric(predict(fit)[, 1L]), as.numeric(a$draws[, "mu_intercept"]), tolerance = 0)
  }
})

test_that("both corrections recover the moments of five dependent estimates", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  # An autoregressive covariance has no common-factor representation.
  d <- data.frame(y = c(.45, .1, .32, -.05, .28), id = 1:5)
  V <- .04 * .6^abs(outer(1:5, 1:5, "-"))
  tau <- .1
  run <- function() bselmodel.mv(yi = y, V = V, random = ~ 1 | id, data = d, measure = "SMD",
    prior_effect = prior("normal", list(0, .35)), prior_heterogeneity = prior("point", list(tau)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3))), effect_direction = "positive",
    chains = 2L, sample = 500L, adapt = 250L, burnin = 0L, thin = 1L, seed = 5L,
    silent = TRUE, convergence_checks = NULL, parallel = FALSE)

  uses_exchange <- function(fit) {
    groups <- .analysis(fit)$model$sampler_plan_spec$groups
    any(vapply(groups, function(g) isTRUE(g$exchange), TRUE))
  }
  # Only the integrated correction measures the proposal error directly.
  # Exercise that original rule with the same model, seed and grid.
  integrated <- function() {
    testthat::local_mocked_bindings(.dense_selection_exchange = function(spec) FALSE,
                                    .package = "RoBMA")
    run()
  }
  ordinary <- integrated()
  info <- selection_sampler_info(fit = ordinary)
  expect_false(uses_exchange(ordinary))
  expect_true(all(attr(info, "details")$warm > 0))
  expect_equal(info$sampling_ordinary, info$sampling_proposed)
  expect_equal(info$sampling_ordinary_accepted, info$sampling_accepted)
  expect_gt(info$acceptance_rate, .95)

  # The default also samples auxiliary observations. These attempts do
  # not count towards the warm-up fallback. Sampling rejections do count.
  expect_no_warning(exchange <- run())
  a <- .analysis(exchange)
  expect_true(uses_exchange(exchange))
  info <- selection_sampler_info(fit = exchange)
  counters <- attr(info, "details")
  expect_equal(sort(counters$chain), 1:2)
  expect_true(all(counters$method == "CorrectedSlice" & counters$warm == 0))
  expect_true(all(counters$proposed == 500))
  expect_equal(info$sampling_proposed, 1000)
  expect_equal(info$sampling_simulated, info$sampling_proposed)
  expect_equal(info$sampling_simulated_accepted, info$sampling_accepted)
  # Reversing the sign of the projected mean shift lowers acceptance
  # below .8 on this design even with a correct final ratio.
  expect_gt(info$acceptance_rate, .825)
  expect_lt(info$sampling_simulated_accepted, info$sampling_simulated)
  expect_equal(counters$simulated, counters$proposed)
  expect_equal(counters$simulated_accepted, counters$accepted)
  expect_equal(info$sampling_accepted, sum(counters$accepted))
  expect_equal(info$acceptance_rate, info$sampling_accepted / info$sampling_proposed)
  expect_equal(info$min_acceptance, .9)
  # Each chain is below 1,000 proposals. The pooled rate remains visible.
  expect_true(is.na(info$min_sampler_rate))
  # The warning judges the corrections by integration alone. Replace the
  # counts of each chain by 500 of them and 5,000 accepted auxiliary draws.
  judge <- function(accepted) {
    counts <- .sampler_details(a)
    counts$details[c("proposed", "ordinary", "simulated", "simulated_accepted")] <- list(5500, 500, 5000, 5000)
    counts$details$ordinary_accepted <- accepted
    counts$details$accepted <- accepted + 5000
    testthat::local_mocked_bindings(.sampler_details = function(a) counts, .package = "RoBMA")
    .check_sampler(exchange)
  }
  expect_no_warning(judge(c(450, 450)))
  expect_warning(judge(c(450, 449)), class = "RoBMA_selection_sampler_low_acceptance")
  for (i in seq_len(nrow(counters))) {
    x <- a$draws[a$chain == counters$chain[i], "mu_intercept"]
    rejected <- counters$proposed[i] - counters$accepted[i]
    # The first transition alone lacks a preceding saved value.
    expect_true((rejected - sum(diff(x) == 0)) %in% 0:1)
  }

  covariance <- V + diag(tau^2, 5L)
  precision <- solve(covariance)
  grid <- seq(-1.2, 1.4, length.out = 131L)
  log_posterior <- vapply(grid, function(mu) {
    normalizer <- .selection_native(d$y, list(rep(mu, 5L), as.numeric(covariance), sqrt(diag(V)), stats::qnorm(.975),
      c(1, .3), c(1, 2), c(1, 2, 2, 2, 2), c(1, 0, 512, 8192, 8, .005, 1), 0), normalizer = TRUE)
    stats::dnorm(mu, 0, .35, log = TRUE) - .5 * sum((d$y - mu) * (precision %*% (d$y - mu))) - normalizer
  }, numeric(1L))
  weight <- exp(log_posterior - max(log_posterior))
  target <- c(sum(grid * weight), sum(grid^2 * weight)) / sum(weight)
  # At the default spacing an omitted correction can give similar moments.
  .corrected_cache_policy()
  coarse <- run()
  expect_gt(selection_sampler_info(fit = coarse)$sampling_simulated, 0)
  for (fit in list(ordinary, exchange, coarse)) {
    expect_equal(selection_sampler_info(fit = fit)$fallback_samplers, 0L)
    summary <- .pair_diagnostic(fit)
    expect_lt(summary$mcse[1L], .012)
    expect_lt(summary$mcse[2L], .004)
    expect_true(all(abs(summary$mean - target) < 5 * summary$mcse + .0005))
  }
})

.publication_normalizer <- function(covariance, se, mu, weight) {
  n <- nrow(covariance)
  .selection_native(rep(0, n), list(rep(mu, n), as.numeric(covariance), rep(se, n), stats::qnorm(.975),
    c(1, weight), c(1, 2), rep(2, n), c(1, 0, 512, 8192, 8, .005, 1), 0), normalizer = TRUE)
}

test_that("publication probabilities of unlikely blocks meet the tolerance", {
  # The sampling errors are autoregressive and the rest is independent, so
  # that one integral for each estimate gives the probability.
  se <- .2
  tau <- .1
  cutoff <- stats::qnorm(.975) * se
  x <- seq(-8, 8, length.out = 401L) * se
  step <- x[2L] - x[1L]
  forward <- outer(x, x, function(from, to) stats::dnorm(to, .6 * from, se * sqrt(1 - .6^2))) * step
  for (n in c(5L, 8L)) for (mu in c(-.1, 0)) for (weight in c(.1, .03)) {
    covariance <- se^2 * .6^abs(outer(seq_len(n), seq_len(n), "-")) + diag(tau^2, n)
    published <- weight + (1 - weight) * stats::pnorm((mu + x - cutoff) / tau)
    value <- published
    for (i in seq_len(n - 1L)) value <- published * drop(forward %*% value)
    exact <- log(sum(stats::dnorm(x, 0, se) * value) * step)
    expect_lt(abs(.publication_normalizer(covariance, se, mu, weight) - exact), .01)
  }
})

test_that("publication probabilities include paths with a rare first step", {
  # Few paths start with a significant estimate, but they contribute most.
  # The value is from Gauss-Legendre quadrature of the Gaussian transitions.
  covariance <- .01 * .9^abs(outer(1:5, 1:5, "-"))
  expect_lt(abs(.publication_normalizer(covariance, .1, -.25, .03) + 16.162706), .01)
})

test_that("model averages move between selection and no selection for blocks of five", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  set.seed(11)
  studies <- 4L
  V <- .04 * .6^abs(outer(1:5, 1:5, "-"))
  tau <- .1
  weights <- c(1, .5)
  covariance <- V + diag(tau^2, 5L)
  y <- replicate(studies, .2 + as.numeric(t(chol(covariance)) %*% rnorm(5L)))
  fit <- RoBMA.mv(yi = y, V = kronecker(diag(studies), V), random = ~ 1 | id, measure = "SMD", effect_direction = "positive",
    data = data.frame(y = as.numeric(y), id = seq_along(y)),
    prior_effect = prior("normal", list(0, .35)), prior_effect_null = NULL,
    prior_heterogeneity = prior("point", list(tau)), prior_heterogeneity_null = NULL,
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(weights)), prior_bias_null = prior_none(),
    chains = 2L, sample = 1500L, adapt = 250L, burnin = 0L, seed = 3L,
    silent = TRUE, convergence_checks = NULL, parallel = FALSE)

  # The studies share one covariance and so one normalizer.
  precision <- solve(covariance)
  nonsignificant <- y < stats::qnorm(.975) * .2
  log_joint <- vapply(seq(-1.2, 1.4, length.out = 131L), function(mu) {
    normalizer <- .selection_native(y[, 1L], list(rep(mu, 5L), as.numeric(covariance), rep(.2, 5L), stats::qnorm(.975),
      weights, c(1, 2), 1 + nonsignificant[, 1L], c(1, 0, 512, 8192, 8, .005, 1), 0), normalizer = TRUE)
    none <- stats::dnorm(mu, 0, .35, log = TRUE) - .5 * sum((y - mu) * (precision %*% (y - mu)))
    c(none, none + sum(nonsignificant) * log(weights[2L]) - studies * normalizer)
  }, numeric(2L))
  mass <- rowSums(exp(log_joint - max(log_joint)))
  selected <- matrix(fit$analysis$draws[, "bias_indicator"] == 2, ncol = 2L)
  expect_lt(max(abs(colMeans(selected) - mass[2L] / sum(mass))), .05)
})

test_that("exact and rounded normalizers share a budget but have separate identities", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  .corrected_cache_policy(bytes = 16384)
  cached <- .corrected_pair(250L, 1L)
  info <- selection_cache_info()
  expect_equal(info$component, c("total","exact","coarse"))
  expect_true(all(info$entries > 0))
  expect_true(all(info$hits > 0))
  expect_gt(info$evictions[1L], 0)
  expect_lte(info$peak_bytes[1L], 16384)
  for (field in c("entries","allocated_bytes","hits","misses","evictions")) {
    expect_equal(info[[field]][1L], sum(info[[field]][2:3]))
  }
  state <- .Call(C_rm_selection_snapshot, NULL)
  expect_gt(length(state), 0L)
  exact <- selection_cache_info(component = "exact")
  empty <- selection_cache_info(clear = TRUE, component = "coarse")
  expect_equal(empty$entries + empty$hits + empty$misses, 0)
  expect_identical(selection_cache_info(component = "exact"), exact)
  selection_cache_info(clear = TRUE)
  .Call(C_rm_selection_snapshot, state)
  expect_equal(selection_cache_info()$entries, info$entries)
  coarse <- selection_cache_info(component = "coarse")
  selection_cache_info(clear = TRUE, component = "exact")
  expect_identical(selection_cache_info(component = "coarse"), coarse)

  # Replaying one exact score twice should hit only the exact namespace.
  a <- .analysis(cached)
  theta <- a$draws[1L, , drop = FALSE]
  ll <- .joint_log_lik(a, theta)
  expect_identical(.joint_log_lik(a, theta), ll)
  expect_gt(selection_cache_info(component = "exact")$hits, 0)
  after <- selection_cache_info(component = "coarse")
  expect_equal(after$hits, coarse$hits)
  expect_equal(after$misses, coarse$misses)

  .corrected_cache_policy(bytes = 0)
  uncached <- .corrected_pair(250L, 1L)
  expect_identical(as.numeric(as_draws_matrix(uncached)), as.numeric(as_draws_matrix(cached)))
  expect_true(all(selection_cache_info()$entries == 0))
})

test_that("finite readout reports exact conditional probabilities for both chains", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  .corrected_cache_policy(probability = "mu_intercept_indicator")
  d <- .corrected_fixture()
  V <- matrix(c(.04,.01,.01,.04), 2L)
  fit <- RoBMA.mv(yi = y, V = V, random = ~1 | id, data = d, measure = "SMD",
    prior_effect = prior("point", list(.15)), prior_effect_null = prior("point", list(0)),
    prior_heterogeneity = prior("point", list(.12)), prior_heterogeneity_null = NULL,
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1,.15))), prior_bias_null = NULL,
    effect_direction = "positive", chains = 2L, sample = 500L, thin = 2L, adapt = 100L,
    burnin = 0L, seed = 421L, silent = TRUE, convergence_checks = NULL, parallel = FALSE)
  a <- .analysis(fit)
  info <- selection_sampler_info(fit = fit)
  expect_identical(names(attr(info, "assignments")), "RoBMA::FiniteReadout")
  expect_true(info$complete)
  expect_equal(info$sampling_proposed, 0)
  expected <- .pair_likelihood(c(0,.15))
  expected <- expected / sum(expected)
  probabilities <- attr(info, "probabilities")[["mu_intercept_indicator"]]
  expect_equal(dim(probabilities), c(1000L, 2L))
  expect_lt(max(abs(sweep(probabilities, 2L, expected, "-"))), 1e-5)
  expect_equal(selection_cache_info(component = "coarse")$misses, 0)
  included <- as.numeric(as_draws_matrix(fit)[, "mu_intercept_indicator"]) == 2
  expect_equal(as.numeric(a$draws[, "mu_intercept"]), .15 * included)
  expect_lt(abs(mean(included) - expected[2L]), 5 * sqrt(prod(expected)/length(included)))
})

# Change worker layout when extending a fit. The probability trace is
# sampled during the indicator transition, before storage thinning.
.readout_pair <- function(thin, parallel) {
  d <- .corrected_fixture()
  V <- matrix(c(.04,.01,.01,.04), 2L)
  BMA.mv(yi = y, V = V, random = ~1 | id, data = d, measure = "SMD",
    prior_effect = prior("point", list(.15)), prior_effect_null = prior("point", list(0)),
    prior_heterogeneity = prior("normal", list(0, .15), list(0, Inf)),
    prior_heterogeneity_null = NULL, chains = 2L, sample = 120L / thin, thin = thin,
    adapt = 500L / thin, burnin = 20L / thin, seed = 421L,
    silent = TRUE, convergence_checks = NULL, parallel = parallel, cores = if (parallel) 2L else 1L)
}

test_that("thinned PSOCK readouts follow their chain and run after worker redistribution", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  .corrected_cache_policy(probability = "mu_indicator")
  full <- .readout_pair(1L, FALSE)
  thinned <- .readout_pair(2L, TRUE)
  compare <- function(full, thinned, runs) {
    info <- selection_sampler_info(fit = thinned)
    detail <- attr(info, "details")
    expect_true(info$complete)
    expect_equal(nrow(detail), 2L*runs)
    expect_equal(detail$run, rep(seq_len(runs), each = 2L))
    expect_equal(detail$chain, rep(1:2, runs))
    expect_true(all(detail$method == "FiniteReadout"))
    prob <- function(f) attr(selection_sampler_info(fit = f), "probabilities")[["mu_indicator"]]
    all <- prob(full)
    observed <- prob(thinned)
    # The first stored iteration in each run is a recorded transition.
    # Equal, even run lengths keep its parity across chain boundaries.
    keep <- seq(1L, nrow(all), by = 2L)
    expect_gt(stats::sd(all[, 2L]), .001)
    expect_equal(nrow(observed), nrow(as_draws_matrix(thinned)))
    expect_lt(max(abs(rowSums(observed) - 1)), 1e-5)
    expect_lt(max(abs(all[keep, , drop = FALSE] - observed)), 1e-5)
    expect_lt(max(abs(as_draws_matrix(full)[keep, ] - as_draws_matrix(thinned))), 1e-5)
  }
  compare(full, thinned, 1L)
  # Preserve the fitted policy even when the session default changes.
  RoBMA.options(sampler.probabilities = character())
  extended_full <- stats::update(full, sample_extend = 60L, adapt = 500L, parallel = TRUE, cores = 2L)
  extended_thin <- stats::update(thinned, sample_extend = 30L, adapt = 250L, parallel = FALSE, cores = 1L)
  compare(extended_full, extended_thin, 2L)
})
