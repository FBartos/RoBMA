.gate_fit <- function(..., mods = ~ x, direction = "positive", random = ~ 1 | site/study/es) {
  d <- data.frame(y = c(.2, .3, .1, -.15, .42, .25, .3, .7, .6, .35, .27, .12),
                  x = rep(c(-.1, .3, .1, .4), 3L), se = rep(c(.1, .18), 6L),
                  study = rep(1:6, each = 2L), lab = rep(1:6, each = 2L),
                  site = rep(1:3, each = 4L), es = 1:12)
  if (direction == "negative") d$y <- -d$y
  args <- list(yi = d$y, sei = d$se, mods = mods, data = d, effect_direction = direction,
               measure = "SMD", sample = 120L, burnin = 100L, adapt = 100L, chains = 2L,
               seed = 679083L, silent = TRUE, convergence_checks = NULL, ...)
  if (is.null(random)) args$cluster <- d$study else args$random <- random
  do.call(if (is.null(random)) RoBMA else RoBMA.mv, args)
}

test_that("moderated averages can move location gates with sampled study intercepts", {
  plan <- function(fit) fit$analysis$model$sampler_plan_spec$joint_gates
  previous <- RoBMA.options()[c("sampler.joint", "sampler.blocks", "sampler.gates", "sampler.probabilities")]
  on.exit(do.call(RoBMA.options, previous))
  fit <- .gate_fit()
  g <- plan(fit)
  expect_identical(g$sizes, c(6L, 3L))
  expect_identical(g$labels, 2:7)
  expect_length(g$nodes, 13L)
  expect_true(any(fit$analysis$draws[, "bias_indicator"] %in% g$labels))
  expect_identical(plan(.gate_fit(direction = "negative"))$sign, -1)
  expect_null(plan(.gate_fit(random = NULL)))
  expect_null(plan(.gate_fit(random = ~ 1 | study/es)))
  expect_null(plan(.gate_fit(prior_effect = prior("normal", list(0, .3), prior_weights = 2))))

  expect_null(plan(.gate_fit(mods = NULL)))
  expect_null(plan(.gate_fit(bias_exempt = rep(c(TRUE, FALSE), 6L))))
  RoBMA.options(sampler.blocks = FALSE)
  expect_null(plan(.gate_fit()))
  RoBMA.options(sampler.blocks = TRUE, sampler.gates = FALSE)
  expect_null(plan(.gate_fit()))
  RoBMA.options(sampler.gates = TRUE, sampler.probabilities = "bias_indicator")
  expect_null(plan(.gate_fit()))
  RoBMA.options(sampler.probabilities = character(), sampler.joint = "off")
  expect_null(plan(.gate_fit()))
  expect_identical(plan(stats::update(fit, sample_extend = 40L)), g)
})

test_that("a compiler supporting only Gaussian averages keeps that update", {
  original <- BayesTools::bt_sampler_program
  testthat::local_mocked_bindings(
    bt_sampler_program = function(..., average = NULL) {
      if ("joint_gates" %in% names(list(...))) stop("Unexpected joint_gates argument.")
      original(..., average = average)
    },
    .package = "BayesTools"
  )
  plan <- .gate_fit(random = NULL)$analysis$model$sampler_plan_spec
  expect_null(plan$joint_gates)
  expect_true(length(plan$average) > 0L)
})

test_that("a frequent variance trade needs a finest nested intercept with the same switch", {
  fine <- rep(1:6, each = 2L)
  coarse <- rep(1:3, each = 4L)
  declare <- function(groups, gates = rep("u", length(groups) + 1L), integrated = length(groups) + 1L) {
    .nested_trade(list(membership = groups, retained = seq_along(groups), integrated = integrated), gates)
  }
  expect_identical(declare(list(fine, coarse)), c(1L, 3L))
  expect_identical(declare(list(coarse, fine)), c(2L, 3L))
  expect_identical(declare(list(fine, coarse, fine), c("u", "u", "v", "u")), c(1L, 4L))
  expect_null(declare(list(fine)))
  expect_null(declare(list(fine, fine)))
  expect_null(declare(list(fine, rep(1:3, 4L))))
  expect_null(declare(list(fine, coarse), c("u", "v", "u")))
  expect_null(declare(list(fine, coarse), integrated = c(3L, 4L)))
  expect_null(declare(list(fine, NULL)))
  fit <- .gate_fit(random = list(~ 1 | site/study/es, ~ 1 | lab))
  expect_identical(fit$analysis$model$sampler_plan_spec$effects$working$frequent, c(2L, 1L))
})

test_that("location updates require resolved response and moderator contributions", {
  plan <- function(center, se = .00105, x = rep(c(0, 2), 12L), mods = ~ x) {
    d <- data.frame(site = rep(1:4, each = 6L), study = rep(1:12, each = 2L),
                    row = 1:24, x = x, se = se, year = 1980 + rep(1:6, 4L))
    d$y <- center + rep(c(-1, 1), 12L) * se
    fit <- RoBMA.mv(yi = y, sei = se, mods = mods, random = ~ 1 | site/study/row,
      data = d, measure = "SMD", effect_direction = "positive",
      standardize_continuous_predictors = FALSE, prior_effect = prior("normal", list(0, 1)),
      prior_mods = prior("normal", list(0, .065)), prior_heterogeneity = prior("point", list(1e-12)),
      prior_heterogeneity_null = NULL, chains = 1L, sample = 100L, adapt = 100L, burnin = 100L,
      seed = 260519L, silent = TRUE, convergence_checks = NULL)
    fit$analysis$model$sampler_plan_spec$joint_gates
  }
  expect_length(plan(9)$nodes, 20L)
  expect_null(plan(9.5))
  expect_null(plan(100, se = 1.05e-6))
  # A single raw year keeps its update in this design.
  years <- 1990 + 1:24
  expect_length(plan(.25, .01, years)$nodes, 20L)
  expect_null(plan(.25, .01, years, ~ x + year))
  narrow <- 69.713592529296875 + rep(c(-1, 1), 12L) * 2^-21
  expect_null(plan(.001, 1.05e-6, narrow))
  X <- cbind(1, rep(c(0, 2), 12L) * .065)
  expect_true(.average_resolved(rep(-9, 24L), X, rep(.00105, 24L)^2))
  expect_false(.average_resolved(rep(9, 24L), X, c(1e-5, rep(.00105, 23L))^2))
})

test_that("a joint gate proposal does not need selection derivatives in extreme tails", {
  d <- data.frame(x = c(-1, rep(0:1, each = 7L)), se = .01, site = rep(1:3, each = 5L),
                  study = rep(c(1, 1, 2, 2, 2), 3L), es = 1:15)
  for (weight in c(0, 1e17)) {
    d$y <- if (weight == 0) c(rep(.0201, 8L), rep(1.7, 7L)) else .16 + .037*d$x
    law <- prior_weightfunction("one-sided", steps = .025, weights = wf_fixed(c(1, weight)))
    models <- c(rep(list(law), 6L), list(prior_PET("normal", list(0, .35), list(0, Inf)),
                                        prior_PEESE("normal", list(0, .65), list(0, Inf))))
    fit <- RoBMA.mv(yi = y, sei = se, random = ~ 1 | site/study/es, data = d,
      mods = ~ x, measure = "SMD",
      prior_heterogeneity = prior("point", list(.001)), prior_heterogeneity_null = NULL,
      prior_bias = models, prior_bias_null = prior_none(), effect_direction = "positive",
      chains = 2L, sample = 120L, adapt = 150L, burnin = 250L, seed = 348919L,
      silent = TRUE, convergence_checks = NULL)
    plan <- fit$analysis$model$sampler_plan_spec$joint_gates
    expect_true(length(plan$nodes) > 0L)
    expect_true(any(fit$analysis$draws[, "bias_indicator"] %in% plan$labels))
    expect_true(all(is.finite(fit$analysis$draws)))
  }
})
