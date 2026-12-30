.gate_fit <- function(..., mods = ~ x, direction = "positive", random = NULL) {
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
  expect_identical(g$sizes, 6L)
  expect_identical(g$labels, 2:7)
  expect_length(g$nodes, 10L)
  expect_true(any(fit$analysis$draws[, "bias_indicator"] %in% g$labels))
  expect_identical(plan(.gate_fit(direction = "negative"))$sign, -1)
  nested <- plan(.gate_fit(random = ~ 1 | site/study/es))
  expect_setequal(nested$sizes, c(3L, 6L))
  expect_length(nested$nodes, 13L)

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
  plan <- .gate_fit()$analysis$model$sampler_plan_spec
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
