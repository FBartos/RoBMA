# The EDR and Missing N describe all conducted studies in every selection model.

conducted_data <- function() {
  data.frame(study = rep(1:4, each = 3), id = 1:12, se = rep(c(.1, .15, .2, .25), 3),
             y = c(.31, .12, .45, -.1, .3, .05, .5, .42, .2, .1, -.2, .6))
}

# Mean .2, SD .3 between and .2 within studies, publication probability .2 of nonsignificant estimates
conducted_fit <- function(type, sample = 500L, data = conducted_data(), ...) {
  point <- function(x) prior("point", list(x))
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .2)), model = selection_model(...))
  common <- list(data = data, measure = "SMD", effect_direction = "positive", prior_effect = point(.2), prior_bias = bias,
                 chains = 1L, sample = sample, burnin = 50L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  heterogeneity <- if (type == "mv") {
    list(V = data$se^2, random = list(~ 1 | study, ~ 1 | id),
         prior_heterogeneity = prior_random(study = random_block(sd = point(.3)), id = random_block(sd = point(.2))))
  } else {
    list(sei = data$se, prior_heterogeneity = point(sqrt(.13)))
  }
  if (type == "cluster") heterogeneity <- c(heterogeneity, list(cluster = data$study, prior_heterogeneity_allocation = point(.09 / .13)))
  do.call(if (type == "mv") bselmodel.mv else bselmodel, c(list(yi = data$y), heterogeneity, common))
}

conducted_summary <- function(fit) {
  z <- as_zplot(fit)
  c(EDR = mean(z$zplot$estimates$EDR), missing = summary(z)$estimates["Missing N", 1L])
}

# Publication units of estimates with SDs given the context, averaged over contexts on a normal grid
conducted_reference <- function(se, units, context_sd, inner_sd, factor_sd = 0) {
  u <- seq(-8, 8, by = .02)
  p <- stats::dnorm(u) * .02
  z <- stats::qnorm(.975)
  mass <- tail <- 0
  for (unit in units) {
    # Estimates of a unit are independent given the shared integrated factor.
    published <- function(m) {
      Reduce("*", lapply(unit, function(i) .2 + .8 * stats::pnorm(z * se[i], m, inner_sd[i], lower.tail = FALSE)))
    }
    power <- function(i, m, sd) stats::pnorm(-z * se[i], m, sd) + stats::pnorm(z * se[i], m, sd, lower.tail = FALSE)
    for (i in unit) {
      center <- .2 + context_sd[i] * u
      probability <- if (factor_sd > 0) {
        vapply(center, function(m) sum(p * published(m + factor_sd * u)), numeric(1))
      } else {
        published(center)
      }
      mass <- mass + sum(p / probability)
      tail <- tail + sum(p / probability * power(i, center, sqrt(inner_sd[i]^2 + factor_sd^2)))
    }
  }
  c(EDR = tail / mass, missing = mass - length(se))
}

test_that("equal selection models report the same conducted studies", {
  d <- conducted_data()
  single <- transform(d, study = id)
  none <- conducted_summary(conducted_fit("none", 50L))
  together <- conducted_summary(conducted_fit("cluster", 50L, single, other_random_effects = "integrate"))
  expect_equal(together, none, tolerance = 1e-6)
  expect_equal(none, conducted_reference(d$se, as.list(1:12), rep(0, 12), sqrt(.13 + d$se^2)), tolerance = 1e-6)
  expected <- conducted_reference(d$se, as.list(1:12), rep(.3, 12), sqrt(.04 + d$se^2))
  expect_equal(conducted_summary(conducted_fit("cluster", 50L)), expected, tolerance = 1e-4)
  expect_equal(conducted_summary(conducted_fit("mv", 50L)), expected, tolerance = 1e-4)
})

test_that("estimates of a study go missing together under integrated selection", {
  d <- conducted_data()
  units <- split(1:12, d$study)
  expected <- conducted_reference(d$se, units, rep(0, 12), sqrt(.04 + d$se^2), factor_sd = .3)
  for (type in c("cluster", "mv")) {
    fit <- conducted_fit(type, 20L, other_random_effects = "integrate")
    expect_equal(conducted_summary(fit), expected, tolerance = 1e-4)
  }
  z <- as_zplot(fit)
  expect_identical(z$zplot$target$reference, "conducted_studies")
  expect_null(z$zplot$target$missing_count_reason)
  curve <- prepare_plot(z, "zplot_lines", from = -15, to = 20, by = .05, extrapolate = TRUE)$payload$curve
  expect_equal(sum(curve$y) * .05, mean(z$zplot$estimates$weights), tolerance = 1e-4)
})

# Mass and share beyond the threshold of the extrapolated curve
conducted_curve <- function(fit, by = .02) {
  curve <- prepare_plot(as_zplot(fit), "zplot_lines", from = -15 + by / 2, to = 20, by = by, extrapolate = TRUE,
                        max_samples = 20L)$payload$curve
  c(EDR = sum(curve$y[abs(curve$x) > stats::qnorm(.975)]) / sum(curve$y), missing = nrow(conducted_data()) * (sum(curve$y) * by - 1))
}

test_that("selection on the sampling errors keeps the steps of the weight function", {
  d <- conducted_data()
  fit <- conducted_fit("none", 20L, known_sampling_variance = "condition")
  # Given its sampling error and effect, an estimate is published with probability one or .2.
  expected <- conducted_reference(d$se, as.list(1:12), d$se, rep(sqrt(.13), 12))
  expect_equal(conducted_summary(fit), expected, tolerance = 1e-4)
  expect_equal(conducted_curve(fit), expected, tolerance = .005)
  point <- function(x) prior("point", list(x))
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .2)), model = selection_model(known_sampling_variance = "condition"))
  fixed <- bselmodel(yi = d$y, sei = d$se, measure = "SMD", effect_direction = "positive", prior_effect = point(0), prior_bias = bias,
                     prior_heterogeneity = point(0), chains = 1L, sample = 20L, burnin = 50L, adapt = 200L, seed = 1L,
                     silent = TRUE, convergence_checks = NULL)
  expected <- c(EDR = (.025 / .2 + .025) / (.975 / .2 + .025), missing = 12 * (.975 / .2 + .025 - 1))
  expect_equal(conducted_summary(fixed), expected, tolerance = 1e-4)
  expect_equal(conducted_curve(fixed), expected, tolerance = .005)
  # Three estimates of a study have three sampling errors and a common effect.
  joint <- conducted_fit("cluster", 5L, known_sampling_variance = "condition", other_random_effects = "integrate")
  set.seed(1)
  n <- 4e4
  cut <- stats::qnorm(.975)
  terms <- vapply(split(d$se, d$study), function(se) {
    context <- .2 + matrix(stats::rnorm(3 * n), n) %*% diag(se)
    u <- seq(-6, 6, by = .1)
    inverse <- 1 / Reduce("+", lapply(u, function(x) {
      stats::dnorm(x) * .1 * Reduce("*", lapply(1:3, function(i) .2 + .8 * stats::pnorm(cut * se[i], context[, i] + .3 * x, .2, lower.tail = FALSE)))
    }))
    power <- Reduce("+", lapply(1:3, function(i) {
      stats::pnorm(-cut * se[i], context[, i], sqrt(.13)) + stats::pnorm(cut * se[i], context[, i], sqrt(.13), lower.tail = FALSE)
    }))
    c(3 * mean(inverse), mean(inverse * power))
  }, numeric(2))
  expected <- c(EDR = sum(terms[2L, ]) / sum(terms[1L, ]), missing = sum(terms[1L, ]) - 12)
  expect_equal(conducted_summary(joint), expected, tolerance = .015)
  expect_equal(conducted_curve(joint, .05), expected, tolerance = .03)
})

test_that("estimates with correlated sampling errors go missing together", {
  d <- transform(conducted_data(), se = .15)
  point <- function(x) prior("point", list(x))
  bias <- function(...) prior_weightfunction("one-sided", .025, wf_fixed(c(1, .2)), model = selection_model(...))
  fit <- function(V, random, heterogeneity, ...) {
    bselmodel.mv(yi = y, V = V, random = random, data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(.2),
                 prior_bias = bias(...), prior_heterogeneity = heterogeneity, chains = 1L, sample = 20L, burnin = 50L, adapt = 200L,
                 seed = 1L, silent = TRUE, convergence_checks = NULL)
  }
  V <- .15^2 * (.5 * outer(d$study, d$study, "==") + diag(.5, 12))
  intercepts <- list(~ 1 | study, ~ 1 | id)
  sds <- prior_random(study = random_block(sd = point(.3)), id = random_block(sd = point(.2)))
  units <- split(1:12, d$study)
  shared <- .15 * sqrt(.5)
  expected <- conducted_reference(d$se, units, rep(.3, 12), rep(sqrt(.04 + shared^2), 12), factor_sd = shared)
  result <- fit(V, intercepts, sds)
  expect_equal(conducted_summary(result), expected, tolerance = .001)
  expect_equal(conducted_curve(result), expected, tolerance = .005)
  # Retained correlated errors do not link the estimates.
  expected <- conducted_reference(d$se, as.list(1:12), rep(sqrt(.09 + .15^2), 12), rep(.2, 12))
  expect_equal(conducted_summary(fit(V, intercepts, sds, known_sampling_variance = "condition")), expected, tolerance = .001)

  # The retained variance of a random slope depends on the predictor.
  d$x <- rep(c(-1, 0, 2), 4)
  slope <- prior_random(study = random_block(terms = list(intercept = point(.2), x = point(.15))))
  expected <- conducted_reference(d$se, as.list(1:12), sqrt(.04 + .0225 * d$x^2), d$se)
  a <- .analysis(fit(diag(d$se^2), ~ diag(1 + x | study), slope, other_random_effects = "condition"))
  scaled <- as.numeric(a$mv$kernel[[2L]][cbind(1:12, 1:12)])
  expected <- conducted_reference(d$se, as.list(1:12), sqrt(.04 + .0225 * scaled), d$se)
  terms <- .z_conducted(a, 1:5, set_selection_likelihood_control(), stats::qnorm(.975))
  expect_equal(c(EDR = terms[1L, 2L] / terms[1L, 1L], missing = 12 * (terms[1L, 1L] - 1)), expected, tolerance = 1e-4)
})

test_that("best results and studies without heterogeneity count whole publications", {
  d <- conducted_data()
  nonsignificant <- stats::pnorm(stats::qnorm(.975) * d$se, .2, sqrt(.13 + d$se^2))
  # A publication without a significant estimate is published with probability .2.
  group <- c(1, 1, 1, 1, 1, 2, 2, 3, 4, 4, 4, 4)
  fit <- conducted_fit("none", 20L, transform(d, study = group), weight_rule = "best", group = "study")
  published <- 1 - .8 * vapply(split(nonsignificant, group), prod, numeric(1))
  expect_equal(conducted_summary(fit)[["missing"]], sum(table(group) / published) - 12, tolerance = 1e-4)

  point <- function(x) prior("point", list(x))
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .2)), model = selection_model(other_random_effects = "integrate"))
  fit <- bselmodel(yi = d$y, sei = d$se, cluster = d$study, measure = "SMD", effect_direction = "positive", prior_effect = point(.2),
                   prior_heterogeneity = prior("uniform", list(0, .5)), prior_heterogeneity_allocation = point(.5), prior_bias = bias,
                   chains = 1L, sample = 20L, burnin = 50L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  expect_equal(lengths(.publication_units(a, FALSE)), rep(3L, 4L))
  a <- as.list.environment(a)
  a$draws[1:10, "tau"] <- 0
  terms <- .z_conducted(a, 1:10, set_selection_likelihood_control(), stats::qnorm(.975))
  published <- vapply(split(1 - .8 * stats::pnorm(stats::qnorm(.975), .2 / d$se), d$study), prod, numeric(1))
  expect_equal(terms[, 1L], rep(sum(3 / published) / 12, 10), tolerance = 1e-4)
})

test_that("exempt estimates and other bias models are never missing", {
  d <- conducted_data()
  point <- function(x) prior("point", list(x))
  exempt <- rep(c(TRUE, FALSE, FALSE), 4)
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .2)), model = selection_model(other_random_effects = "integrate"))
  fit <- function(fun, ...) {
    fun(yi = d$y, sei = d$se, cluster = d$study, measure = "SMD", effect_direction = "positive", prior_effect = point(.2),
        prior_heterogeneity = point(sqrt(.13)), prior_heterogeneity_allocation = point(.09 / .13), chains = 1L, burnin = 50L,
        adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL, ...)
  }
  open <- which(!exempt)
  expected <- conducted_reference(d$se[open], split(seq_along(open), d$study[open]), rep(0, 8), sqrt(.04 + d$se[open]^2), factor_sd = .3)
  expect_equal(conducted_summary(fit(bselmodel, prior_bias = bias, bias_exempt = exempt, sample = 20L))[["missing"]],
               expected[["missing"]], tolerance = 1e-4)

  # PET shifts the published estimates and not the conducted studies.
  average <- fit(RoBMA, prior_bias = list(bias, prior_PET("point", list(1))), prior_effect_null = NULL, prior_heterogeneity_null = NULL,
                 prior_bias_null = NULL, sample = 200L)
  a <- .analysis(average)
  pet <- which(a$bias$kind[a$draws[, "bias_indicator"]] == "PET")[1:5]
  terms <- .z_conducted(a, pet, set_selection_likelihood_control(), stats::qnorm(.975))
  center <- .2 / d$se
  sd <- sqrt(1 + .13 / d$se^2)
  power <- stats::pnorm(-stats::qnorm(.975), center, sd) + stats::pnorm(stats::qnorm(.975), center, sd, lower.tail = FALSE)
  expect_equal(terms, matrix(c(1, mean(power)), 5L, 2L, byrow = TRUE), tolerance = 1e-10)
})

test_that("an infinite number of conducted studies is an error", {
  d <- transform(conducted_data(), y = .5)
  point <- function(x) prior("point", list(x))
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, 0)), model = selection_model(weight_rule = "best", group = "study"))
  fit <- bselmodel(yi = y, sei = se, cluster = study, data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(.2),
                   prior_heterogeneity = point(.4), prior_heterogeneity_allocation = point(1), prior_bias = bias, chains = 1L,
                   sample = 20L, burnin = 50L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  expect_error(as_zplot(fit), "infinite", class = "RoBMA_zplot_integration_error")
})

test_that("the default number of draws depends on joint publication and curves do not depend on the workers", {
  fit <- conducted_fit("cluster", 1500L)
  expect_length(as_zplot(fit)$zplot$estimates$EDR, 1500L)
  fit <- conducted_fit("cluster", 1500L, weight_rule = "best", group = "study")
  z <- as_zplot(fit)
  expect_length(z$zplot$estimates$EDR, 1000L)
  curve <- function(parallel) {
    prepare_plot(z, "zplot_lines", from = -3, to = 5, by = .5, extrapolate = TRUE, max_samples = 20L, parallel = parallel, cores = 2)$payload$curve
  }
  expect_equal(curve(TRUE), curve(FALSE), tolerance = 1e-12)
})
