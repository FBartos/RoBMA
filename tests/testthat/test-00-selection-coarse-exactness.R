context("Exactness of the corrected sampler on cluster and factor selection blocks")
source(testthat::test_path("common-functions.R"))
skip_on_cran()

# The corrected sampler draws a slice transition on the surrogate (the exact
# numerator minus the log normalizer of rule 3 of the block's own schedule) and
# accepts it with the exact-to-surrogate ratio, so its invariant law is the exact
# posterior whatever the quality of the surrogate. The models are a location
# mu ~ t(4) with y = 0 observed on the rows of one selection block; their exact
# posterior moments follow from QUADPACK (helper-selection-coarse-exactness.R).
# The schedules are crude, so that rule 3 has three nodes (per axis) while the
# exact kernel accepts a later rung; an uncorrected chain on the surrogate would
# sample another posterior, which each test asserts to be many Monte Carlo
# standard errors away from the exact one.

.expect_corrected_chain_is_exact <- function(kind, draws = 10000L) {

  skip_if_not_installed("rjags")
  skip_if_not_installed("coda")
  setup <- .coarse_exactness_setup(kind)

  # The exact kernel accepts a rule later than the surrogate's third at states
  # across the posterior bulk, at a visibly different normalizer.
  rungs <- .coarse_exactness_rungs(setup, c(-2, -1.3, -.6, .3))
  expect_false(anyNA(rungs[["accepted_rule"]]))
  expect_true(all(rungs[["accepted_rule"]] > 3L))
  expect_true(all(rungs[["gap"]] > 1e-2))
  expect_true(all(rungs[["surrogate_vs_rule"]] < 1e-12))

  exact_tracker <- new.env()
  exact_tracker$relative_error <- 0
  exact <- .coarse_exactness_moments(setup, function(mu) {
    .coarse_exactness_quadpack_log_normalizer(setup, mu, exact_tracker)
  }, exact_tracker)
  surrogate_tracker <- new.env()
  surrogate_tracker$relative_error <- 0
  surrogate_only <- .coarse_exactness_moments(setup, function(mu) {
    .coarse_exactness_rule_log_normalizer(setup, mu, setup$orders[3L])
  }, surrogate_tracker)

  chain <- .coarse_exactness_chain(setup, draws)
  expect_identical(chain$samplers, "RoBMA::CoarseCorrectedSlice")
  counters <- chain$counters
  expect_identical(counters[["proposed"]], as.numeric(draws))
  expect_identical(counters[["accepted"]] + counters[["correction_rejected"]], as.numeric(draws))
  expect_gte(counters[["correction_rejected"]], 0.05 * draws)

  values      <- chain$draws
  observables <- cbind(mean = values, variance = (values - mean(values))^2)
  ess         <- as.numeric(coda::effectiveSize(coda::mcmc(observables)))
  mcse        <- sqrt(apply(observables, 2L, stats::var) / ess)
  estimate    <- c(mean(values), stats::var(values))
  reference   <- c(exact$mean, exact$variance)
  reference_error <- c(exact$mean_error, exact$variance_error)
  uncorrected <- c(surrogate_only$mean, surrogate_only$variance)
  expect_true(all(is.finite(mcse)) && all(mcse > 0))
  expect_true(all(ess >= 200))
  # the surrogate-only target is another distribution: an uncorrected chain fails
  expect_true(all(abs(reference - uncorrected) >= 8 * mcse))
  # the corrected chain is the exact one
  expect_true(all(abs(estimate - reference) <= 6 * mcse + 2 * reference_error))
  invisible(list(estimate = estimate, reference = reference, uncorrected = uncorrected,
                 mcse = mcse, ess = ess, counters = counters, rungs = rungs))
}


test_that("corrected chains on a cluster and a rank-two factor block run and correct (smoke)", {

  skip_if_not_installed("rjags")
  for (kind in c("cluster", "factor")) {
    setup  <- .coarse_exactness_setup(kind)
    chain  <- .coarse_exactness_chain(setup, 500L)
    counts <- chain$counters
    expect_identical(chain$samplers, "RoBMA::CoarseCorrectedSlice", info = kind)
    expect_identical(counts[["proposed"]], 500, info = kind)
    expect_identical(counts[["accepted"]] + counts[["correction_rejected"]], 500, info = kind)
    # the crude third rule is wrong, so the correction has something to reject
    expect_gt(counts[["correction_rejected"]], 0, label = kind)
    expect_true(all(is.finite(chain$draws)), info = kind)
  }
})


test_that("the corrected chain on a rank-one cluster block targets the exact posterior", {

  skip_if_not_certification("The 4 s cluster reference runs in the numerical-kernels case.")
  result <- .expect_corrected_chain_is_exact("cluster")
})


test_that("the corrected chain on a rank-two factor block targets the exact posterior", {

  skip_if_not_certification("The nested QUADPACK reference runs in the numerical-kernels case.")
  result <- .expect_corrected_chain_is_exact("factor")
})


# The residual SD and the loadings of a block can be sampled (models that
# integrate random effects): the parents that change during sampling are then
# the residual SD of a cluster, or one loading column of a factor block, and the
# sampler must read them at every update. The location is fixed and the sampled
# parameter has the posterior
#   p(s | y) ~ dunif(s) N(y | mu, S(s)) / A(s),
# whose moments follow from QUADPACK over s, with A by QUADPACK (cluster) or by
# a Gauss-Hermite rule of 40 nodes per axis (factor), whose distance from the rule
# of 64 nodes bounds its error.
.expect_sampled_parameter_chain_is_exact <- function(kind, draws = 8000L) {

  skip_if_not_installed("rjags")
  skip_if_not_installed("coda")
  setup    <- .coarse_exactness_setup(kind)
  location <- -2
  y        <- location + c(-.3, .2, -.8, .1)
  pattern  <- c(0, 0, 1, 1)
  if (kind == "cluster") {
    range <- c(.3, 1.5)
    varied <- function(value) { changed <- setup; changed$residual_sd <- rep(value, 4L); changed }
    numerator <- function(value) {
      .coarse_gaussian_log_density(y, location, rep(value, 4L), setup$loading)
    }
    hand <- .coarse_hand_model("cluster", 4L, 1L, setup$rules,
      data = list(y = y, means = rep(location, 4L), loading = as.numeric(setup$loading)),
      definitions = "  sdr ~ dunif(0.3, 1.5)\n  for (j in 1:4) { residual_sd[j] <- sdr }",
      inits = list(sdr = .8))
    monitor <- "sdr"
  } else {
    range <- c(.05, 1)
    varied <- function(value) {
      changed <- setup
      changed$loading <- cbind(setup$loading[, 1L], value * pattern)
      changed
    }
    numerator <- function(value) {
      .coarse_gaussian_log_density(y, location, setup$residual_sd, varied(value)$loading)
    }
    hand <- .coarse_hand_model("factor", 4L, 2L, setup$rules,
      data = list(y = y, means = rep(location, 4L), residual_sd = setup$residual_sd,
                  load1 = setup$loading[, 1L], pattern = pattern),
      definitions = paste0("  lam ~ dunif(0.05, 1)\n  for (j in 1:4) {\n",
                           "    loading[j, 1] <- load1[j]\n    loading[j, 2] <- lam * pattern[j]\n  }"),
      inits = list(lam = .5))
    monitor <- "lam"
  }
  # the sampled parameter's node gets the corrected sampler
  expect_identical(hand$samplers, "RoBMA::CoarseCorrectedSlice", info = kind)

  exact_tracker <- new.env()
  exact_tracker$relative_error <- 0
  rule_log_a <- function(value, order) {
    .coarse_exactness_rule_log_normalizer(varied(value), location, order)
  }
  exact_log_a <- if (kind == "cluster") {
    function(value) .coarse_exactness_quadpack_log_normalizer(varied(value), location, exact_tracker)
  } else {
    function(value) rule_log_a(value, 40L)
  }
  if (kind == "factor") {
    # the largest distance of the 40-node rule from the 64-node rule, across the range, is
    # the error allowed for the reference (far below the Monte Carlo error)
    distance <- vapply(seq(.05, 1, length.out = 12L), function(value) {
      abs(rule_log_a(value, 40L) - rule_log_a(value, 64L))
    }, numeric(1L))
    expect_lte(max(distance), 1e-5)
    exact_tracker$relative_error <- 2 * max(distance)
  }
  exact <- .coarse_moments_1d(function(value) numerator(value) - exact_log_a(value),
                              range[1L], range[2L], exact_tracker)
  surrogate_tracker <- new.env()
  surrogate_tracker$relative_error <- 0
  surrogate_only <- .coarse_moments_1d(function(value) numerator(value) - rule_log_a(value, setup$orders[3L]),
                                       range[1L], range[2L], surrogate_tracker)

  chain <- .coarse_hand_chain(hand, monitor, draws)
  counters <- chain$counters
  expect_identical(counters[["proposed"]], as.numeric(draws), info = kind)
  expect_identical(counters[["accepted"]] + counters[["correction_rejected"]], as.numeric(draws), info = kind)
  expect_gt(counters[["correction_rejected"]], 0, label = kind)

  values      <- chain$draws
  observables <- cbind(mean = values, variance = (values - mean(values))^2)
  ess         <- as.numeric(coda::effectiveSize(coda::mcmc(observables)))
  mcse        <- sqrt(apply(observables, 2L, stats::var) / ess)
  estimate    <- c(mean(values), stats::var(values))
  reference   <- c(exact$mean, exact$variance)
  uncorrected <- c(surrogate_only$mean, surrogate_only$variance)
  expect_true(all(ess >= 200), info = kind)
  # the surrogate-only target is another distribution, at least in the mean
  expect_gte(abs(reference[1L] - uncorrected[1L]), 8 * mcse[1L])
  expect_true(all(abs(estimate - reference) <= 6 * mcse + 2 * c(exact$mean_error, exact$variance_error)),
              info = kind)
  invisible(list(estimate = estimate, reference = reference, surrogate_only = uncorrected,
                 mcse = mcse, ess = ess, counters = counters))
}


test_that("the corrected chain is exact when the residual SD of a cluster block is sampled", {

  skip_if_not_certification("The 1 s cluster chain runs in the numerical-kernels case.")
  result <- .expect_sampled_parameter_chain_is_exact("cluster")
})


test_that("the corrected chain is exact when a loading column of a factor block is sampled", {

  skip_if_not_certification("The 3 s factor reference runs in the numerical-kernels case.")
  result <- .expect_sampled_parameter_chain_is_exact("factor")
})


# A mixture of weight rules: the vector rule is a node of an indicator, product in
# one state and the one-sided best-weight rule in the other. In the product state the
# sampler corrects a (crude) coarse rule, in the best state its surrogate is the exact
# density; the indicator itself is updated by the stock sampler, so the chain
# targets the joint posterior of mu and the indicator, with the observed weights
# equal to one under both rules. References: QUADPACK over mu for each state,
# with the normalizer of the product rule by QUADPACK over the latent axis and the
# one-sided best rule's by its closed form in the same integral.
.expect_mixture_chain_is_exact <- function(draws = 5000L) {

  skip_if_not_installed("rjags")
  skip_if_not_installed("coda")
  setup <- .coarse_exactness_setup("cluster")
  y     <- c(.3, .1, .5, .2)
  hand <- .coarse_hand_model("cluster", 4L, 1L, setup$rules,
    data = list(y = y, residual_sd = setup$residual_sd, loading = as.numeric(setup$loading)),
    definitions = "  mu ~ dt(0, 1, 4)\n  for (j in 1:4) { means[j] <- mu }\n  ind ~ dcat(c(.5, .5))\n  vr <- ind - 1",
    vector_rule = "vr", inits = list(mu = -.25, ind = 1))
  expect_true("RoBMA::CoarseCorrectedSlice" %in% hand$samplers)

  tracker <- new.env()
  tracker$relative_error <- 0
  # the exact kernels' normalizers of both rules are the references' (log scale)
  for (mu in c(-2, -.5, 1)) {
    block <- .coarse_block("cluster", mean = rep(mu, 4L), residual_sd = setup$residual_sd,
      loading = setup$loading, sei = rep(1, 4L), omega = setup$omega, obs_bin = rep(1L, 4L),
      x = y, rules = setup$rules)
    product <- .coarse_probe(block, 3L)
    best    <- .coarse_probe(.coarse_block_set(block, 20L, 1), 3L)
    expect_lte(abs(product[["numerator"]] - product[["exact"]] -
      .coarse_exactness_quadpack_log_normalizer(setup, mu, tracker)), 1e-3)
    expect_lte(abs(best[["numerator"]] - best[["exact"]] -
      .coarse_exactness_best_log_normalizer(setup, mu, tracker)), 1e-3)
    expect_true(best[["exact_fallback"]])
  }

  log_density <- function(normalizer) function(mu) {
    stats::dt(mu, df = 4, log = TRUE) +
      .coarse_gaussian_log_density(y, mu, setup$residual_sd, setup$loading) - normalizer(mu)
  }
  product_density <- log_density(function(mu) .coarse_exactness_quadpack_log_normalizer(setup, mu, tracker))
  best_density    <- log_density(function(mu) .coarse_exactness_best_log_normalizer(setup, mu, tracker))
  rule_density    <- log_density(function(mu) .coarse_exactness_rule_log_normalizer(setup, mu, setup$orders[3L]))
  reference <- product_density(0)
  parts <- list(product = .coarse_raw_moments(product_density, -14, 8, reference),
                best    = .coarse_raw_moments(best_density, -14, 8, reference),
                rule    = .coarse_raw_moments(rule_density, -14, 8, reference))
  summarize <- function(components) {
    values <- Reduce(`+`, lapply(parts[components], `[[`, "values"))
    errors <- Reduce(`+`, lapply(parts[components], `[[`, "errors"))
    summary <- .coarse_moment_summary(values, errors, tracker$relative_error)
    best_weight <- parts$best$values[1L] / values[1L]
    c(mean = summary$mean, variance = summary$variance, best = if ("best" %in% components) best_weight else 0,
      mean_error = summary$mean_error, variance_error = summary$variance_error,
      best_error = (sum(errors[1L]) / values[1L]) + 2 * tracker$relative_error)
  }
  exact <- summarize(c("product", "best"))
  surrogate_only <- summarize(c("rule", "best"))

  # the indicator is a screened indicator, whose changes of level the process
  # counters count with the location's proposals
  expect_true("RoBMA::ScreenedFinite" %in% hand$samplers)
  chain <- .coarse_hand_chain(hand, c("mu", "ind"), draws)
  counters <- chain$counters
  expect_gt(counters[["proposed"]], draws)
  expect_identical(counters[["accepted"]] + counters[["correction_rejected"]], counters[["proposed"]])
  expect_gte(counters[["correction_rejected"]], 0.05 * draws)

  mu <- chain$draws[, "mu"]
  best_state <- as.numeric(chain$draws[, "ind"] == 2)
  observables <- cbind(mean = mu, variance = (mu - mean(mu))^2, best = best_state)
  ess  <- as.numeric(coda::effectiveSize(coda::mcmc(observables)))
  mcse <- sqrt(apply(observables, 2L, stats::var) / ess)
  estimate  <- c(mean(mu), stats::var(mu), mean(best_state))
  reference <- unname(exact[c("mean", "variance", "best")])
  allowance <- unname(exact[c("mean_error", "variance_error", "best_error")])
  uncorrected <- unname(surrogate_only[c("mean", "variance", "best")])
  expect_true(all(ess >= 200))
  # the indicator visits both states, and the surrogate-only law (the product state with
  # the normalizer of rule 3, the best state exact) is a different law: a yardstick for the
  # power of the test, not the law an uncorrected chain would reach
  expect_true(all(mean(best_state) > .05, mean(best_state) < .95))
  expect_true(all(abs(reference - uncorrected)[c(1L, 3L)] >= 8 * mcse[c(1L, 3L)]))
  expect_true(all(abs(estimate - reference) <= 6 * mcse + 2 * allowance))
  invisible(list(estimate = estimate, reference = reference, uncorrected = uncorrected, mcse = mcse,
                 ess = ess, counters = counters))
}


test_that("the corrected chain is exact when the weight rule is a mixture of product and best", {

  skip_if_not_certification("The 5 s mixture chain runs in the numerical-kernels case.")
  result <- .expect_mixture_chain_is_exact()
})


# A corrected chain on a dense three-row step-selection child keeps its options
# and cache capacity, rejects corrections, and matches the posterior mean,
# variance and a grid-periodic expectation integrated with QUADPACK.
.selection_corrected_sampler_regression <- function(
    sampler_stats = function() RoBMA::selection_sampler_info(), draws = 5000L) {

  stopifnot(is.function(sampler_stats), length(draws) == 1L,
    is.finite(draws), draws >= 2000L, draws == as.integer(draws))
  stopifnot(requireNamespace("RoBMA", quietly = TRUE),
    requireNamespace("rjags", quietly = TRUE),
    requireNamespace("coda", quietly = TRUE),
    requireNamespace("BayesTools", quietly = TRUE))
  option_names <- c("selection.sampler", "selection.coarse_grid",
                    "selection.cache_max_bytes", "selection.coarse_max_rules",
                    "selection.coarse_min_acceptance")
  old_options <- RoBMA::RoBMA.options()
  stopifnot(all(option_names %in% names(old_options)))
  on.exit(do.call(RoBMA::RoBMA.options, old_options[option_names]), add = TRUE)
  grid <- c(mean = .35, variance = .10, log_weight = .25)
  # the corrected kernel throughout: its counters and exactness are tested
  configure <- function(value, capacity) {

    RoBMA::RoBMA.options(selection.sampler = "slice.coarse",
      selection.coarse_grid = value, selection.cache_max_bytes = capacity,
      selection.coarse_max_rules = 3L, selection.coarse_min_acceptance = 0)
    invisible(NULL)
  }

  rho <- .4
  omega <- .2
  covariance <- matrix(rho, 3L, 3L)
  diag(covariance) <- 1
  rules <- RoBMA:::.selection_joint_cluster_quadrature_rules(
    c(7L, 15L, 31L, 63L, 127L, 255L, 511L, 1023L))
  design <- BayesTools::selection_qmc_design(6L, 512L, 8L, 9049L)
  data <- list(y = rep(0, 3L), covariance = covariance[lower.tri(covariance, diag = TRUE)],
    sei = rep(1, 3L), omega = c(1, omega), obs_bin = rep(1, 3L),
    z_lower = c(0, -1e300), z_upper = c(1e300, 0),
    qmc = as.numeric(design), nqmc = length(design),
    nodes = rules$nodes, log_weights = rules$log_weights, orders = rules$orders,
    nq = length(rules$nodes), nr = length(rules$orders))
  syntax <- "model {
    mu ~ dt(0, 1, 4)
    for (j in 1:3) { means[j] <- mu }
    y[1:3] ~ dselnorm_mnorm_step(means[1:3], covariance[1:6], sei[1:3],
      omega[1:2], z_lower[1:2], z_upper[1:2], obs_bin[1:3],
      1, 1, 1, qmc[1:nqmc], 512, 8, 0.005, 0,
      nodes[1:nq], log_weights[1:nq], orders[1:nr])
  }"
  create <- function(seed) {

    connection <- textConnection(syntax)
    on.exit(close(connection), add = TRUE)
    fit <- rjags::jags.model(connection, data = data,
      inits = list(mu = -.25, .RNG.name = "base::Mersenne-Twister", .RNG.seed = seed),
      n.chains = 1L, n.adapt = 0L, quiet = TRUE)
    assigned <- rjags::list.samplers(fit)
    stopifnot(identical(names(assigned), "RoBMA::CoarseCorrectedSlice"),
      length(assigned[[1L]]) == 1L,
      as.character(assigned[[1L]]) %in% c("mu", "means[1]"))
    # JAGS may name the common stochastic node through its means[1] alias.
    attr(fit, "sampled_node") <- as.character(assigned[[1L]])
    fit
  }
  adapt <- function(fit) {

    for (batch in seq_len(5L)) {
      ready <- rjags::adapt(fit, 100L, end.adaptation = FALSE)
    }
    stopifnot(isTRUE(ready))
    stopifnot(isTRUE(rjags::adapt(fit, 0L, end.adaptation = TRUE)))
    invisible(NULL)
  }
  sample <- function(fit, n) {

    values <- as.matrix(rjags::coda.samples(fit, c("mu", "means"), n.iter = n,
      thin = 1L, progress.bar = "none"))
    stopifnot(all(vapply(1:3, function(j) identical(as.numeric(values[, "mu"]),
      as.numeric(values[, paste0("means[", j, "]")]), num.eq = FALSE), logical(1L))))
    as.numeric(values[, "mu"])
  }

  # Two models own the same original policy/RNG state. A later option change
  # changes future factory construction and shared cache capacity only.
  configure(grid, 4 * 1024^2)
  first <- create(18431L)
  second <- create(18431L)
  adapt(first)
  adapt(second)
  first_draws <- sample(first, 100L)
  configure(c(mean = .8, variance = .4, log_weight = .7), 0)
  second_draws <- sample(second, 100L)
  stopifnot(identical(first_draws, second_draws, num.eq = FALSE))
  rm(first, second)

  # Independent Gaussian-factor integral. It uses base-R QUADPACK, not the
  # native normalizer, its covariance envelope, or its GH rule implementation.
  inner_error <- 0
  acceptance <- function(mu) {

    integral <- stats::integrate(function(z) {
      stats::dnorm(z) * (omega + (1 - omega) * stats::pnorm(
        (mu + sqrt(rho) * z) / sqrt(1 - rho)))^3
    }, -Inf, Inf, rel.tol = 1e-11, abs.tol = 1e-12, subdivisions = 200L)
    stopifnot(identical(integral$message, "OK"), integral$value > 0)
    inner_error <<- max(inner_error, integral$abs.error)
    integral$value
  }
  half_sum <- (1 + omega) / 2
  zero_reference <- half_sum^3 + half_sum * (1 - omega)^2 * 3 * asin(rho) / (2 * pi)
  stopifnot(abs(acceptance(0) - zero_reference) <= 5e-11)
  information <- 3 / (1 + 2 * rho)
  moment <- function(observable, subdivisions = 200L) {

    stats::integrate(function(mu) vapply(mu, function(value) {
      core <- exp(stats::dt(value, df = 4, log = TRUE) - information * value^2 / 2)
      if (core == 0) return(0)
      observable(value) * core / acceptance(value)
    }, numeric(1L)), -Inf, Inf, rel.tol = 1e-10, abs.tol = 1e-12,
      subdivisions = subdivisions)
  }
  integrals <- lapply(0:2, function(power) moment(function(value) value^power))
  stopifnot(all(vapply(integrals, function(x) identical(x$message, "OK"), logical(1L))))
  values <- vapply(integrals, `[[`, numeric(1L), "value")
  errors <- vapply(integrals, `[[`, numeric(1L), "abs.error")
  reference_mean <- values[2L] / values[1L]
  reference_second <- values[3L] / values[1L]
  reference_variance <- reference_second - reference_mean^2
  # A missing/sign-reversed correction can leave a periodic sawtooth in log
  # density. Its first sine harmonic can be visible when low moments look good.
  # The actual smooth posterior's expectation is integrated, never set to zero.
  mean_grid_width <- grid[["mean"]] * max(data$sei)
  oscillatory <- function(value) sin(2 * pi * value / mean_grid_width)
  oscillatory_integral <- moment(oscillatory, subdivisions = 500L)
  stopifnot(identical(oscillatory_integral$message, "OK"))
  reference_oscillatory <- oscillatory_integral$value / values[1L]
  # QUADPACK error estimates remain estimates. They are reported separately
  # from MCSE and are far below the intended stochastic comparison scale.
  stopifnot(values[1L] > errors[1L], reference_second > 0, inner_error < omega^3)
  relative_inner_error <- inner_error / omega^3
  moment_error <- (errors[2:3] + abs(c(reference_mean, reference_second)) * errors[1L]) /
    (values[1L] - errors[1L])
  moment_error <- moment_error + 2 * relative_inner_error / (1 - relative_inner_error) *
    c(sqrt(reference_second), reference_second)
  oscillatory_error <- (oscillatory_integral$abs.error +
    abs(reference_oscillatory) * errors[1L]) / (values[1L] - errors[1L]) +
    2 * relative_inner_error / (1 - relative_inner_error)
  reference_error <- c(moment_error[1L], moment_error[2L] +
    2 * abs(reference_mean) * moment_error[1L] + moment_error[1L]^2,
    oscillatory_error)
  stopifnot(reference_variance > 0, all(is.finite(reference_error)))

  configure(grid, 4 * 1024^2)
  fit <- create(74891L)
  adapt(fit)
  for (batch in seq_len(5L)) stats::update(fit, n.iter = 100L, progress.bar = "none")
  counters <- function() {

    values <- sampler_stats()
    required <- c("proposed", "accepted", "correction_rejected")
    stopifnot(all(required %in% names(values)))
    if (is.data.frame(values)) stopifnot(nrow(values) == 1L)
    stats::setNames(as.numeric(unlist(values[required], use.names = FALSE)), required)
  }
  before <- counters()
  values_drawn <- numeric(draws)
  for (start in seq.int(1L, draws, by = 100L)) {
    count <- min(100L, draws - start + 1L)
    values_drawn[seq.int(start, length.out = count)] <- sample(fit, count)
  }
  after <- counters()
  transitions <- after[names(before)] - before
  stopifnot(transitions[["proposed"]] == draws,
    transitions[["accepted"]] + transitions[["correction_rejected"]] == draws,
    transitions[["correction_rejected"]] > 0)
  oscillatory_draws <- oscillatory(values_drawn)
  estimate <- c(mean(values_drawn), stats::var(values_drawn), mean(oscillatory_draws))
  observables <- cbind(mean = values_drawn,
    variance = (values_drawn - mean(values_drawn))^2, sin_grid = oscillatory_draws)
  ess <- as.numeric(coda::effectiveSize(coda::mcmc(observables)))
  mcse <- sqrt(apply(observables, 2L, stats::var) / ess)
  reference <- c(reference_mean, reference_variance, reference_oscillatory)
  comparison <- data.frame(quantity = c("mean", "variance", "sin_grid"), estimate = estimate,
    reference = reference, difference = estimate - reference,
    MCSE = mcse, ESS = ess, reference_error_estimate = reference_error,
    standardized_error = (estimate - reference) / mcse)
  stopifnot(all(is.finite(mcse)), all(mcse > 0), all(ess >= 200),
    all(abs(estimate - reference) <= 6 * mcse + 2 * reference_error))
  invisible(list(comparison = comparison, transitions = transitions,
    immutable_grid_and_cache_capacity_bitwise = TRUE,
    independent_inner_error_estimate = inner_error,
    reference_normalizer = values[1L], grid = grid, draws = draws,
    oscillatory_reference = list(mean_grid_width = mean_grid_width,
      numerator = oscillatory_integral$value,
      numerator_absolute_error_estimate = oscillatory_integral$abs.error,
      normalized_expectation = reference_oscillatory,
      normalized_error_estimate = oscillatory_error)))
}


test_that("corrected selection sampling preserves priors, state and target", {

  skip_if_not_certification("The QUADPACK-referenced chain (about 2 s) runs in the numerical-kernels case.")
  skip_on_cran()
  result <- .selection_corrected_sampler_regression()
  expect_true(result$immutable_grid_and_cache_capacity_bitwise)
  expect_gt(result$transitions[["correction_rejected"]], 0)
  expect_true(all(abs(result$comparison$standardized_error) < 6))
})
