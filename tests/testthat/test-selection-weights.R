# A likelihood weight counts an estimate as that many estimates. If publication
# conditions on the estimate-level effect, each has its own effect.
.weighted_reports <- data.frame(y = -c(.31, .05, .62, .18), se = c(.17, .18, .21, .15), g = c(1, 1, 2, 2), w = c(3, .5, 1, 2))

# Density of one selected report with its effect integrated out. Outcomes are in the direction of the selection.
.selected_report <- function(y, m, h, se, cuts, omega) {
  bin <- 1L + sum(y < cuts * se)
  t <- seq(-40, 40, by = .02) * (h + se)
  # Log probabilities of the bins from upper and lower tails
  upper <- vapply(cuts, function(z) stats::pnorm(z * se, t, se, lower.tail = FALSE, log.p = TRUE), t)
  mass <- cbind(-Inf, upper)[, seq_along(cuts), drop = FALSE]
  mass <- cbind(upper + log1p(-exp(mass - upper)), stats::pnorm(cuts[length(cuts)] * se, t, se, log.p = TRUE))
  mass <- sweep(mass, 2L, log(omega), "+")
  top <- apply(mass, 1L, max)
  published <- top + log(rowSums(exp(mass - top)))
  value <- stats::dnorm(y, t, se, log = TRUE) + stats::dnorm(t, m, h, log = TRUE) - published
  log(omega[bin]) + max(value) + log(sum(exp(value - max(value))) * .02 * (h + se))
}

.weighted_selection_fit <- function(..., d = .weighted_reports, sample = 5L) {
  point <- function(x) prior("point", list(x))
  args <- list(yi = d$y, sei = d$se, weights = d$w, measure = "SMD", effect_direction = "negative",
    prior_effect = point(-.2), prior_heterogeneity = point(.3),
    prior_bias = prior_weightfunction("one-sided", c(.05, .5), wf_fixed(c(1, .6, .2)), model = selection_model("condition", "condition")),
    chains = 1L, sample = sample, adapt = 500L, burnin = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  args[...names()] <- list(...)
  do.call(bselmodel, args)
}

test_that("the density of a repetition matches direct integration", {
  cases <- expand.grid(y = c(-.2, .33, 1.4), h = c(.05, .3, 2), se = c(.1, .4))
  for (weights in list(c(1, .6, .2), c(1, .01, .5), c(1, .5, 0), c(.3, 1, 1))) for (i in seq_len(nrow(cases))) {
    x <- cases[i, ]
    cuts <- stats::qnorm(c(.05, .5), lower.tail = FALSE)
    bin <- 1L + sum(x$y < cuts * x$se)
    value <- .Call(C_rm_selected_repetitions, x$y, matrix(.1), matrix(x$h), x$se^2, x$se, cuts, matrix(weights, 1L), bin)
    if (weights[bin] == 0) expect_identical(value[1L], -Inf) else
      expect_lt(abs(value[1L] - .selected_report(x$y, .1, x$h, x$se, cuts, weights)), 1e-6)
  }
  # An exempt report, and one without heterogeneity
  one <- function(h, bin) .Call(C_rm_selected_repetitions, .5, matrix(.1), matrix(h), .04, .2, 1.6, matrix(c(1, .4), 1L), bin)[1L]
  expect_equal(one(.3, 0L), stats::dnorm(.5, .1, sqrt(.13), log = TRUE), tolerance = 1e-12)
  expect_equal(one(0, 1L), stats::dnorm(.5, .1, .2, log = TRUE) - log(.4 + .6 * stats::pnorm(.1 / .2 - 1.6)), tolerance = 1e-12)
})

test_that("integrating the sampled effect gives the power of the density of one repetition", {
  d <- .weighted_reports
  cuts <- stats::qnorm(c(.05, .5), lower.tail = FALSE)
  for (cluster in c(FALSE, TRUE)) {
    fit <- if (cluster) .weighted_selection_fit(cluster = d$g, prior_heterogeneity_allocation = prior("point", list(.6))) else .weighted_selection_fit()
    a <- .analysis(fit)
    own <- .auxiliary_names(a, "context1")
    z <- seq(-8, 8, by = .1)
    b <- as.list.environment(a, all.names = TRUE)
    b$draws <- a$draws[rep(1L, length(z)), , drop = FALSE]
    b$draws[, own] <- z
    shared <- if (cluster) .3 * sqrt(.6) * a$draws[1L, .auxiliary_names(a, "context2")][d$g] else 0
    h <- if (cluster) .3 * sqrt(.4) else .3
    rows <- vapply(1:4, function(i) .selection_joint(b, b$draws, .location(b), .tau_draws(b), blocks = i), z)
    value <- log(colSums(stats::dnorm(z) * exp(rows)) * .1)
    exact <- d$w * vapply(1:4, function(i) .selected_report(-d$y[i], .2 - rep_len(shared, 4L)[i], h, d$se[i], cuts, c(1, .6, .2)), 0)
    expect_lt(max(abs(value - exact)), 1e-6)
    if (!cluster) expect_lt(max(abs(sweep(log_lik(fit), 2L, exact))), 1e-5)
  }
})

test_that("scores of weighted estimates average over the effect of the cluster and of every repetition", {
  d <- .weighted_reports
  cuts <- stats::qnorm(c(.05, .5), lower.tail = FALSE)
  fit <- .weighted_selection_fit(cluster = d$g, prior_heterogeneity_allocation = prior("point", list(.6)))
  z <- seq(-6, 6, by = .2)
  density <- vapply(1:4, function(i) vapply(z, function(x) {
    exp(d$w[i] * .selected_report(-d$y[i], .2 - .3 * sqrt(.6) * x, .3 * sqrt(.4), d$se[i], cuts, c(1, .6, .2)))
  }, 0), z)
  integral <- function(rows) log(sum(stats::dnorm(z) * apply(density[, rows, drop = FALSE], 1L, prod)) * .2)
  expect_lt(max(abs(sweep(log_lik(fit), 2L, c(integral(1:2) - c(integral(2), integral(1)), integral(3:4) - c(integral(4), integral(3)))))), 1e-4)
  expect_lt(max(abs(sweep(log_lik(fit, unit = "cluster"), 2L, c(integral(1:2), integral(3:4))))), 1e-4)
})

test_that("the fit samples the posterior of repeated estimates", {
  d <- .weighted_reports
  cuts <- stats::qnorm(c(.05, .5), lower.tail = FALSE)
  fit <- .weighted_selection_fit(prior_effect = prior("normal", list(0, 1)), prior_heterogeneity = prior("uniform", list(0, 1)), sample = 8000L)
  grid <- expand.grid(mu = seq(-1.5, 1.5, by = .05), tau = seq(.02, .98, by = .04))
  score <- mapply(function(mu, tau) sum(d$w * vapply(1:4, function(i) .selected_report(-d$y[i], -mu, tau, d$se[i], cuts, c(1, .6, .2)), 0)),
                  grid$mu, grid$tau) + stats::dnorm(grid$mu, log = TRUE)
  mass <- exp(score - max(score)) / sum(exp(score - max(score)))
  a <- .analysis(fit)
  draws <- list(mu = .location(a)[, 1L], tau = .tau_draws(a)[, 1L])
  for (id in c("mu", "tau")) {
    mean <- sum(mass * grid[[id]])
    sd <- sqrt(sum(mass * (grid[[id]] - mean)^2))
    expect_lt(abs(mean(draws[[id]]) - mean), .1 * sd)
    expect_lt(abs(stats::sd(draws[[id]]) / sd - 1), .1)
  }
})
