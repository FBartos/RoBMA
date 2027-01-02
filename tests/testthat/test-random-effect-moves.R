.moves_data <- function() {
  study <- rep(1:8, each = 2L)
  arm <- rep(0:1, 8L)
  site <- rep(1:4, each = 4L)
  year <- c(-1.2, -.6, -.3, 0, .2, .5, .7, 1)[study]
  data.frame(study, site, es = seq_along(study), arm = factor(c("a", "b")[arm + 1L]), year, dose = rep(c(.2, .7, -.4, 1.1), 4L),
             y = .15 + .2*arm + .1*year + c(.2, -.1, .05, .3, -.2, 0, .1, -.05)[study] +
               c(.03, -.05, .02, .06, -.01, -.04, .05, 0, -.03, .04, .01, -.06, .02, .03, -.02, -.05),
             se = rep(c(.1, .15, .12, .2), 4L))
}
.moves_fit <- function(random, ..., sample = 60L, chains = 1L, seed = 1) {
  bselmodel.mv(yi = y, sei = se, random = random, data = .moves_data(), measure = "SMD", steps = .05,
               effect_direction = "positive", chains = chains, sample = sample, burnin = 60, adapt = 100, seed = seed,
               silent = TRUE, convergence_checks = NULL, ...)
}

test_that("sampled random effects declare moves that leave the likelihood unchanged", {
  # The sampler stops when a move of its first iterations changes the likelihood.
  effects <- function(fit) fit$analysis$model$sampler_plan_spec$effects
  directions <- function(block) sum(vapply(block$units, function(unit) length(unit$weights)/length(block$innovations), 1))

  arms <- effects(.moves_fit(~ us(arm | study), mods = ~ arm + year + dose))
  expect_length(arms$blocks, 1L)
  expect_identical(arms$scale$leaves, 1L)
  expect_length(arms$blocks[[1L]]$covariance, 2L)
  # Every moderator equals a combination of the two arms of a study.
  expect_equal(directions(arms$blocks[[1L]]), 4)

  # One effect by group: only the intercept and year are constant within
  # studies, and only the intercept within sites.
  crossed <- effects(.moves_fit(list(~ 1 | study, ~ 1 | site, ~ 1 | es), mods = ~ arm + year + dose))
  expect_equal(vapply(crossed$blocks, directions, 1), c(2, 1))
  expect_identical(crossed$scale$leaves, 3L)
  expect_length(crossed$scale$shares, 2L)

  # The inclusion switches of a model average do not hide the shares.
  averaged <- effects(RoBMA.mv(yi = y, sei = se, random = list(~ 1 | study, ~ 1 | site), data = .moves_data(),
    measure = "SMD", effect_direction = "positive", prior_bias = prior_weightfunction(steps = .05),
    chains = 1, sample = 60, burnin = 60, adapt = 100, seed = 1, silent = TRUE, convergence_checks = NULL))
  expect_length(averaged$blocks, 2L)
  expect_identical(averaged$scale$leaves, 2L)

  R <- .5^abs(outer(1:8, 1:8, "-"))
  dimnames(R) <- list(1:8, 1:8)
  related <- .moves_fit(list(~ 1 | study, ~ 1 | es), R = list(study = R))
  expect_length(effects(related)$blocks, 1L)

  # In a nested selection model the study effects are sampled and the
  # estimate-level variation stays in the observation variance.
  nested <- effects(.moves_fit(~ 1 | study/es))
  expect_length(nested$blocks, 1L)
  expect_identical(nested$scale$leaves, 2L)
  expect_identical(nested$working, list(y = .moves_data()$y, mean = "obsMean[]", precision = "prec[]"))

  # The between-study variance can be the first leaf of the allocation.
  reordered <- effects(.moves_fit(list(~ 1 | study, ~ 1 | es)))
  expect_identical(reordered$blocks[[1L]]$leaf, 0L)
  expect_identical(reordered$blocks[[1L]]$rows, rep(0:7, each = 2L))
  expect_null(effects(.moves_fit(~ us(arm | study), scale = ~ year)))
  expect_null(effects(.moves_fit(~ 1 | study/es, mods = ~ year, prior_mods = prior_R2())))

  # With almost no variance in one arm, the moderator follows that arm only
  # through large changes of its effects.
  for (seed in c(1, 13)) {
    sparse <- .moves_fit(~ hcs(arm | study), mods = ~ arm, set_contrast_factor_predictors = "meandif", seed = seed,
      prior_heterogeneity = prior_random(allocation = random_variance_allocation("split", terms = "study",
        target = "sd_component", weights = c(.1, .1))))
    expect_length(effects(sparse)$blocks, 1L)
  }
})

test_that("a divided total keeps intercept moves at fixed study loadings", {
  fit <- .moves_fit(list(~ 1 | study, ~ 1 | site, ~ 1 | es), mods = ~ year,
                    prior_mods = prior_R2(), prior_unit_information_sd = 2)
  effects <- fit$analysis$model$sampler_plan_spec$effects
  expect_length(effects$blocks, 2L)
  expect_true(all(vapply(effects$blocks, function(block) length(block$units) == 1L, TRUE)))
  expect_null(effects$scale)
})

test_that("conditioning on estimate effects respects the joint inclusion prior", {
  fit <- RoBMA(yi = y, sei = se, data = .moves_data(), measure = "SMD", mods = ~ year,
               prior_mods = prior_R2(), prior_unit_information_sd = 2,
               selection = selection_model(estimate_random_effects = "condition"),
               effect_direction = "positive", chains = 1L, sample = 60L, burnin = 60L,
               adapt = 100L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  expect_null(fit$analysis$model$sampler_plan_spec$effects)
  expect_equal(nrow(fit$analysis$draws), 60L)
})

test_that("paired count models move study deviations at the active heterogeneity", {
  previous <- RoBMA.options()[c("sampler.joint", "sampler.probabilities")]
  on.exit(do.call(RoBMA.options, previous))
  settings <- list(chains = 1L, sample = 60L, burnin = 60L, adapt = 100L, seed = 25L,
                   silent = TRUE, convergence_checks = NULL)
  effects <- function(fun, arms, ...) {
    fit <- do.call(fun, c(arms, settings, list(...)))
    fit$analysis$model$sampler_plan_spec$effects
  }
  counts <- list(ai = 1:4, ci = 2:5, n1i = rep(10, 4), n2i = rep(10, 4), measure = "OR")
  rates <- list(x1i = 1:4, x2i = 4:1, t1i = rep(20, 4), t2i = rep(15, 4), measure = "IRR")
  for (plan in list(effects(brma.glmm, counts), effects(BMA.glmm, rates))) {
    expect_length(plan$blocks, 1L)
    expect_identical(plan$scale$leaves, 1L)
    expect_identical(plan$blocks[[1L]]$loading, "tau")
    expect_identical(plan$blocks[[1L]]$rows, 0:3)
    expect_null(plan$working)
  }
  expect_null(effects(brma.glmm, counts, prior_heterogeneity = prior("point", list(0))))
  expect_null(effects(brma.glmm, counts, cluster = c(1, 1, 2, 2)))
  # The additional repetitions still depend on the unshifted predictor and SD.
  expect_null(effects(brma.glmm, counts, weights = c(1, 2, 1, 1)))
  expect_null(effects(BMA.glmm, rates, weights = c(1, .5, 1, 1)))
  d <- data.frame(x = 1:4)
  expect_null(effects(BMA.glmm, counts, data = d, scale = ~ x, prior_heterogeneity_null = NULL))
  expect_null(effects(BMA.glmm, counts, data = d, mods = ~ x, prior_mods = prior_R2()))
  expect_null(effects(BMA.glmm, counts, prior_heterogeneity_null = prior("point", list(.14))))
  scaled <- prior("normal", list(.2, .35))
  attr(scaled, "multiply_by") <- "tau"
  modified <- do.call(brma.glmm, c(counts, settings,
    list(data = data.frame(x = sin(1:4)), mods = ~ x, prior_mods = scaled)))
  expect_null(modified$analysis$model$sampler_plan_spec$effects)
  expect_length(modified$analysis$sampler_plan, 0L)
  spike <- effects(BMA.glmm, counts, prior_effect_null = prior("point", list(.12)))
  expect_length(spike$blocks, 1L)
  expect_length(spike$coefficients, 0L)
  RoBMA.options(sampler.joint = "off")
  expect_null(effects(BMA.glmm, rates))
  expect_null(.moves_fit(~ 1 | study/es)$analysis$model$sampler_plan_spec$effects)

  RoBMA.options(sampler.joint = "auto", sampler.probabilities = c("mu_indicator", "tau_indicator"))
  fit <- do.call(BMA.glmm, c(counts, settings))
  units <- fit$analysis$model$sampler_plan_spec$effects$blocks[[1L]]$units
  expect_false(any(vapply(units, function(x) isTRUE(x$whole), TRUE)))
  probabilities <- attr(selection_sampler_info(fit = fit), "probabilities")
  expect_length(probabilities, 2L)
  for (p in probabilities) {
    expect_identical(dim(p), c(60L, 2L))
    expect_equal(rowSums(p), rep(1, 60L), ignore_attr = TRUE)
  }
})

test_that("joint moves of random effects keep the posterior", {
  previous <- RoBMA.options()["sampler.joint"]
  on.exit(do.call(RoBMA.options, previous))
  draws <- lapply(c("auto", "off"), function(joint) {
    RoBMA.options(sampler.joint = joint)
    fit <- .moves_fit(~ cs(arm | study), mods = ~ year, sample = 6000L, chains = 2L)
    expect_identical(is.null(fit$analysis$model$sampler_plan_spec$effects), joint == "off")
    as.matrix(fit$analysis$draws)[, c("mu_intercept", "mu_year", "tau", "correlation")]
  })
  chain <- rep(1:2, each = 6000L)
  for (j in colnames(draws[[1L]])) {
    error <- sqrt(sum(vapply(draws, function(x) BayesTools::bt_mean_mcse(x[, j], chain)^2, 1)))
    expect_lt(abs(mean(draws[[1L]][, j]) - mean(draws[[2L]][, j])), 4*error, label = j)
  }
})

test_that("two effects trade their variance, and their inclusion within the same groups", {
  previous <- RoBMA.options()["sampler.joint"]
  on.exit(do.call(RoBMA.options, previous))
  d <- .moves_data()
  d$relative <- d$study
  R <- .8^abs(outer(1:8, 1:8, "-"))
  dimnames(R) <- list(1:8, 1:8)
  fit <- function(random = list(~ 1 | study, ~ 1 | relative), sample = 60L, chains = 1L, ...) {
    known <- if (any(vapply(random, function(f) "relative" %in% all.vars(f), TRUE))) list(relative = R)
    RoBMA.mv(yi = y, sei = se, random = random, R = known, data = d, measure = "SMD",
      effect_direction = "positive", prior_bias = prior_weightfunction(steps = .05), prior_bias_null = NULL, chains = chains,
      sample = sample, burnin = 200, adapt = 200, seed = 1, silent = TRUE, convergence_checks = NULL, ...)
  }
  pairs <- function(fit) fit$analysis$model$sampler_plan_spec$effects$pairs
  small <- pairs(fit())
  expect_length(small, 1L)
  expect_identical(small[[1L]]$blocks, 1:2)
  expect_identical(small[[1L]]$free, c(1L, 1L))
  expect_true(small[[1L]]$same)
  expect_false(pairs(fit(list(~ 1 | site, ~ 1 | relative)))[[1L]]$same)
  # The switch of a nested formula also removes the effects of the estimates.
  nested <- fit(list(~ 1 | study/es, ~ 1 | relative))
  expect_identical(pairs(nested)[[1L]]$free, c(0L, 1L))
  expect_length(pairs(.moves_fit(list(~ 1 | study, ~ 1 | es), R = list(study = R))), 0L)

  # Effects of different groups switch with proposals from a normal model.
  crossed <- list(~ 1 | study, ~ 1 | site, ~ 1 | es)
  working <- function(fit) fit$analysis$model$sampler_plan_spec$effects$working
  expect_identical(working(fit(crossed))$precision, "prec[]")
  chain <- rep(1:2, each = 8000L)
  for (random in list(list(~ 1 | study, ~ 1 | relative), crossed)) {
    draws <- lapply(c("auto", "off"), function(joint) {
      RoBMA.options(sampler.joint = joint)
      x <- as.matrix(fit(random, sample = 8000L, chains = 2L)$analysis$draws)
      x[, c("mu_intercept", grep("^(tau|topshare|omega)", colnames(x), value = TRUE), grep("Gate", colnames(x), value = TRUE))]
    })
    for (j in colnames(draws[[1L]])[apply(draws[[1L]], 2L, stats::sd) > 0]) {
      error <- sqrt(sum(vapply(draws, function(x) BayesTools::bt_mean_mcse(x[, j], chain)^2, 1)))
      expect_lt(abs(mean(draws[[1L]][, j]) - mean(draws[[2L]][, j])), 4*error, label = paste(length(random), j))
    }
  }
})

test_that("a random slope next to another effect is sampled", {
  for (random in list(list(~ 0 + dose | study, ~ 1 | es), list(~ 0 + dose | study, ~ 1 | es, ~ 1 | site))) {
    expect_identical(nrow(.moves_fit(random)$analysis$draws), 60L)
  }
})

test_that("components with a constant factor of their variance do not trade it", {
  fit <- bselmodel.mv(yi = y, sei = se, random = list(~ 1 | study, ~ 1 | site), data = .moves_data(), measure = "SMD",
    steps = .05, effect_direction = "positive", chains = 1, sample = 60, burnin = 60, adapt = 100, seed = 1, silent = TRUE,
    prior_heterogeneity = prior_random(allocation = random_variance_allocation("split", terms = c("study", "site"),
      scale = "mean_variance")), convergence_checks = NULL)
  moves <- fit$analysis$model$sampler_plan_spec$effects
  expect_length(moves$blocks, 2L)
  expect_length(moves$pairs, 0L)
})

test_that("normal models sample the variance components of integrated effects", {
  previous <- RoBMA.options()["sampler.joint"]
  on.exit(do.call(RoBMA.options, previous))
  set.seed(1)
  d <- expand.grid(study = 1:12, site = 1:5)
  d$sei <- runif(nrow(d), .1, .2)
  d$yi <- rnorm(12, 0, .2)[d$study] + rnorm(5, 0, .2)[d$site] + rnorm(nrow(d), 0, .1) + rnorm(nrow(d), 0, d$sei)
  d$es <- seq_len(nrow(d))
  fit <- function(fun, random, ...) suppressWarnings(fun(yi = yi, sei = sei, random = random, data = d, measure = "SMD",
    chains = 2L, burnin = 500L, adapt = 500L, seed = 1L, autofit = FALSE, ...))
  components <- function(fit) Filter(function(group) group$method == "VarianceComponents", fit$analysis$sampler_plan)
  crossed <- list(~ 1 | study, ~ 1 | site, ~ 1 | es)

  draws <- lapply(c("auto", "off"), function(joint) {
    RoBMA.options(sampler.joint = joint)
    result <- fit(brma.mv, crossed, sample = 6000L)
    expect_length(components(result), if (joint == "auto") 1L else 0L)
    as.matrix(result$analysis$draws)[, c("mu_intercept", "tau", "topshare1", "topshare2")]
  })
  chain <- rep(1:2, each = 6000L)
  for (j in colnames(draws[[1L]])) {
    error <- sqrt(sum(vapply(draws, function(x) BayesTools::bt_mean_mcse(x[, j], chain)^2, 1)))
    expect_lt(abs(mean(draws[[1L]][, j]) - mean(draws[[2L]][, j])), 4*error, label = j)
  }

  RoBMA.options(sampler.joint = "auto")
  average <- fit(BMA.mv, crossed, sample = 100L)
  expect_identical(dim(components(average)[[1L]]$paths), c(3L, 2L))
  expect_length(components(fit(brma.mv, ~ 1 | study, sample = 100L)), 0L)
  expect_length(components(fit(BMA.mv, ~ 1 | study/es, sample = 100L)), 0L)
  # No estimate has the second and the third component
  d$none <- 0
  empty <- fit(brma.mv, list(~ 1 | study, ~ 0 + none | site, ~ 0 + none | es), sample = 100L, standardize_continuous_predictors = FALSE)
  expect_length(components(empty), 0L)
})
