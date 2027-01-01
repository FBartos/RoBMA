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

# The EDR and the number of conducted studies differ in size and are compared separately.
expect_conducted <- function(actual, expected, tolerance) {
  expect_lt(abs(actual[["EDR"]] - expected[["EDR"]]), tolerance)
  expect_lt(abs((12 + actual[["missing"]]) / (12 + expected[["missing"]]) - 1), tolerance)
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
  expect_conducted(together, none, 1e-6)
  expect_conducted(none, conducted_reference(d$se, as.list(1:12), rep(0, 12), sqrt(.13 + d$se^2)), 1e-6)
  expected <- conducted_reference(d$se, as.list(1:12), rep(.3, 12), sqrt(.04 + d$se^2))
  expect_conducted(conducted_summary(conducted_fit("cluster", 50L)), expected, 1e-4)
  expect_conducted(conducted_summary(conducted_fit("mv", 50L)), expected, 1e-4)
})

test_that("estimates of a study go missing together under integrated selection", {
  d <- conducted_data()
  units <- split(1:12, d$study)
  expected <- conducted_reference(d$se, units, rep(0, 12), sqrt(.04 + d$se^2), factor_sd = .3)
  for (type in c("cluster", "mv")) {
    fit <- conducted_fit(type, 20L, other_random_effects = "integrate")
    expect_conducted(conducted_summary(fit), expected, 1e-4)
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
  expect_conducted(conducted_summary(fit), expected, 1e-4)
  expect_conducted(conducted_curve(fit), expected, .005)
  point <- function(x) prior("point", list(x))
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .2)), model = selection_model(known_sampling_variance = "condition"))
  fixed <- bselmodel(yi = d$y, sei = d$se, measure = "SMD", effect_direction = "positive", prior_effect = point(0), prior_bias = bias,
                     prior_heterogeneity = point(0), chains = 1L, sample = 20L, burnin = 50L, adapt = 200L, seed = 1L,
                     silent = TRUE, convergence_checks = NULL)
  expected <- c(EDR = (.025 / .2 + .025) / (.975 / .2 + .025), missing = 12 * (.975 / .2 + .025 - 1))
  expect_conducted(conducted_summary(fixed), expected, 1e-4)
  expect_conducted(conducted_curve(fixed), expected, .005)
  # Three estimates of a study have three sampling errors and a common effect.
  joint <- conducted_fit("cluster", 20L, known_sampling_variance = "condition", other_random_effects = "integrate")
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
  expect_conducted(conducted_summary(joint), expected, .015)
  expect_conducted(conducted_curve(joint, .05), expected, .03)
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
  expect_conducted(conducted_summary(result), expected, .001)
  expect_conducted(conducted_curve(result), expected, .005)
  # Retained correlated errors do not link the estimates.
  expected <- conducted_reference(d$se, as.list(1:12), rep(sqrt(.09 + .15^2), 12), rep(.2, 12))
  expect_conducted(conducted_summary(fit(V, intercepts, sds, known_sampling_variance = "condition")), expected, .001)

  # The retained variance of a random slope depends on the predictor.
  d$x <- rep(c(-1, 0, 2), 4)
  slope <- prior_random(study = random_block(terms = list(intercept = point(.2), x = point(.15))))
  expected <- conducted_reference(d$se, as.list(1:12), sqrt(.04 + .0225 * d$x^2), d$se)
  a <- .analysis(fit(diag(d$se^2), ~ diag(1 + x | study), slope, other_random_effects = "condition"))
  scaled <- as.numeric(a$mv$kernel[[2L]][cbind(1:12, 1:12)])
  expected <- conducted_reference(d$se, as.list(1:12), sqrt(.04 + .0225 * scaled), d$se)
  terms <- .z_conducted(a, 1:5, set_selection_likelihood_control(), stats::qnorm(.975))
  expect_conducted(c(EDR = terms[1L, 2L] / terms[1L, 1L], missing = 12 * (terms[1L, 1L] - 1)), expected, 1e-4)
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

  # Two estimates that correlate only with an exempt estimate are published separately.
  V <- diag(d$se^2)
  V[cbind(c(1, 2, 2, 3), c(2, 1, 3, 2))] <- .5 * c(.015, .015, .03, .03)
  chain <- bselmodel.mv(yi = d$y, V = V, random = ~ 1 | id, data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(.2),
                        prior_heterogeneity = point(.3), prior_bias = bias, bias_exempt = seq_len(12) == 2, chains = 1L, sample = 20L,
                        burnin = 50L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  expect_setequal(lengths(.publication_units(.analysis(chain), FALSE)), 1L)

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

test_that("random slopes and correlated errors include rare studies without a significant estimate", {
  point <- function(x) prior("point", list(x))
  cut <- stats::qnorm(.975)
  d <- data.frame(study = rep(1:4, each = 3), id = 1:12, x = rep(c(-1, 0, 1), 4), y = c(.9, .7, .8, .6, .9, .7, .8, .8, .5, .7, .9, .6))
  V <- .01 * (.5 * outer(d$study, d$study, "==") + diag(.5, 12))
  slope <- function(intercept, x, ...) random_block(terms = list(intercept = point(intercept), x = point(x)), ...)
  fit <- function(mean, weight, ...) {
    bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, weight)), model = selection_model())
    bselmodel.mv(yi = y, data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(mean), prior_bias = bias,
                 standardize_continuous_predictors = FALSE, chains = 1L, sample = 100L, burnin = 50L, adapt = 200L, seed = 1L,
                 silent = TRUE, convergence_checks = NULL, ...)
  }
  # Contexts on a grid of the intercept and slope, and `factor` for the shared integrated error
  reference <- function(mean, weight, sds, factor, inner) {
    u <- seq(-8, 8, by = .1)
    grid <- expand.grid(u, u)
    p <- stats::dnorm(grid[[1L]]) * stats::dnorm(grid[[2L]]) * .01
    context <- lapply(c(-1, 0, 1), function(x) mean + sds[1L] * grid[[1L]] + sds[2L] * x * grid[[2L]])
    published <- 0
    for (f in seq(-6, 6, by = .25)) {
      published <- published + stats::dnorm(f) * .25 * Reduce("*", lapply(context, function(m) {
        weight + (1 - weight) * stats::pnorm(.1 * cut, m + factor * f, inner, lower.tail = FALSE)
      }))
    }
    sd <- sqrt(factor^2 + inner^2)
    power <- Reduce("+", lapply(context, function(m) stats::pnorm(-.1 * cut, m, sd) + stats::pnorm(.1 * cut, m, sd, lower.tail = FALSE)))
    c(EDR = sum(p / published * power) / 3 / sum(p / published), missing = 12 * (sum(p / published) - 1))
  }
  correlated <- fit(.8, .05, V = V, random = ~ diag(1 + x | study), prior_heterogeneity = prior_random(study = slope(.25, .15)))
  expected <- reference(.8, .05, c(.25, .15), sqrt(.005), sqrt(.005))
  expect_conducted(conducted_summary(correlated), expected, .01)
  # Known correlations of the integrated effects link the estimates in both orders of the terms.
  known <- .6 * outer(d$study, d$study, "==") + diag(.4, 12)
  dimnames(known) <- list(1:12, 1:12)
  random <- list(~ diag(1 + x | study), ~ 1 | id)
  sds <- prior_random(study = slope(.08, .06), id = random_block(sd = point(.1)))
  expected <- reference(.15, .25, c(.08, .06), sqrt(.006), sqrt(.014))
  for (terms in list(random, rev(random))) {
    linked <- fit(.15, .25, V = rep(.01, 12), random = terms, R = list(id = known), Rscale = "none", prior_heterogeneity = sds)
    expect_equal(lengths(.publication_units(.analysis(linked), FALSE)), rep(3L, 4L))
    expect_conducted(conducted_summary(linked), expected, .005)
  }
})

# Best result of two estimates with SE .1 and independent retained effects or errors
best_pairs <- function(mean, tau, weight, ..., fun = bselmodel, allocation = list(), sample = 200L) {
  point <- function(x) prior("point", list(x))
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, weight)), model = selection_model(weight_rule = "best", group = "study", ...))
  d <- data.frame(study = rep(1:4, each = 2), y = c(.21, .32, .27, .39, .45, .26, .23, .34))
  do.call(fun, c(list(yi = quote(y), sei = rep(.1, 8), cluster = quote(study), data = d, measure = "SMD", effect_direction = "positive",
                      prior_effect = point(mean), prior_heterogeneity = point(tau), prior_bias = bias, chains = 1L,
                      sample = sample, burnin = 50L, adapt = 200L, seed = 5L, silent = TRUE, convergence_checks = NULL), allocation))
}

test_that("integration_control reaches the publication probabilities", {
  point <- function(x) prior("point", list(x))
  d <- data.frame(study = rep(1:2, each = 5), id = 1:10, y = seq(.1, .5, length.out = 10))
  # Five estimates with unequal correlations need the dense integral.
  V <- .0225 * outer(d$study, d$study, "==") * .8^abs(outer(d$id, d$id, "-"))
  fit <- bselmodel.mv(yi = y, V = V, random = ~ 1 | study, data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(.2),
                      prior_heterogeneity = point(.2), prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .2))),
                      chains = 1L, sample = 10L, burnin = 50L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  mass <- function(...) as_zplot(fit, max_samples = 1, integration_control = set_selection_likelihood_control(...))$zplot$estimates$weights
  expect_false(identical(mass(), mass(seed = 2L)))
  expect_equal(mass(), mass(relative_tolerance = .001), tolerance = .01)
})

test_that("draws are integrated separately by their number of retained effects", {
  point <- function(x) prior("point", list(x))
  allocation <- list(prior_heterogeneity_allocation = point(.5), prior_heterogeneity_allocation_null = point(1),
                     prior_heterogeneity_null = NULL, prior_effect_null = NULL, prior_bias_null = NULL)
  fit <- best_pairs(.3, .2, .5, estimate_random_effects = "condition", fun = RoBMA, allocation = allocation)
  a <- .analysis(fit)
  rho <- a$draws[, "rho"]
  cut <- stats::qnorm(.975)
  u <- seq(-9, 9, by = .1)
  grid <- expand.grid(u, u)
  p <- stats::dnorm(grid[[1L]]) * stats::dnorm(grid[[2L]]) * .01
  exact <- vapply(c(.5, 1), function(share) {
    center <- list(3 + 2 * grid[[1L]], 3 + 2 * (share * grid[[1L]] + sqrt(1 - share^2) * grid[[2L]]))
    inverse <- p / (1 - .5 * stats::pnorm(cut, center[[1L]]) * stats::pnorm(cut, center[[2L]]))
    c(sum(inverse), sum(inverse * (stats::pnorm(-cut, center[[1L]]) + stats::pnorm(cut, center[[1L]], lower.tail = FALSE))))
  }, numeric(2))
  terms <- .z_conducted(a, seq_along(rho), set_selection_likelihood_control(), cut)
  for (i in 1:2) expect_lt(max(abs(colMeans(terms[rho == c(.5, 1)[i], ]) - exact[, i])), .002)
  alone <- which(rho == 1)[1L]
  expect_equal(.z_conducted(a, alone, set_selection_likelihood_control(), cut), terms[alone, , drop = FALSE], tolerance = 1e-12)
})

test_that("the best result with retained sampling errors keeps the steps of the weight function", {
  fit <- best_pairs(.15, 0, .1, known_sampling_variance = "condition")
  cut <- stats::qnorm(.975)
  b <- stats::pnorm(cut, 1.5)
  reference <- function(z) stats::dnorm(z, 1.5) * (1 + 9 * b * (z < cut))
  mass <- 1 + 9 * b^2
  z <- as_zplot(fit)
  expect_lt(abs(mean(z$zplot$estimates$EDR) - (1 - b + stats::pnorm(-cut, 1.5) * (1 + 9 * b)) / mass), .001)
  expect_lt(abs(mean(z$zplot$estimates$weights) / mass - 1), .005)
  curve <- prepare_plot(z, "zplot_lines", from = 1.51, to = 2.51, by = .1, extrapolate = TRUE)$payload$curve
  expect_lt(max(abs(curve$y / reference(curve$x) - 1)), .03)
})

test_that("an infinite number of conducted studies is an error", {
  for (mean in c(.2, .4)) {
    fit <- best_pairs(mean, .11, 0, allocation = list(prior_heterogeneity_allocation = prior("point", list(1))), sample = 20L)
    expect_error(as_zplot(fit), "infinite", class = "RoBMA_zplot_integration_error")
  }
  # The number is finite with less retained heterogeneity.
  fit <- best_pairs(.3, .06, 0, allocation = list(prior_heterogeneity_allocation = prior("point", list(1))), sample = 20L)
  cut <- stats::qnorm(.975)
  mass <- function(power) {
    stats::integrate(function(u) {
      b <- stats::pnorm(cut, 3 + .6 * u, lower.tail = FALSE)
      exp(stats::dnorm(u, log = TRUE)) / (b * (2 - b)) * if (power) b + stats::pnorm(-cut, 3 + .6 * u) else 1
    }, -20, 12, rel.tol = 1e-8)$value
  }
  z <- as_zplot(fit)
  expect_equal(mean(z$zplot$estimates$weights), mass(FALSE), tolerance = 1e-4)
  expect_equal(mean(z$zplot$estimates$EDR), mass(TRUE) / mass(FALSE), tolerance = 1e-4)
})

test_that("weights of zero are refused only if all estimates can become unpublishable", {
  # Opposite random slopes keep one of the two estimates above the cutoff.
  point <- function(x) prior("point", list(x))
  cut <- stats::qnorm(.975)
  d <- data.frame(study = rep(1:4, each = 2), x = rep(c(-1, 1), 4), y = c(.21, .32, .27, .39, .45, .26, .23, .34))
  u <- seq(-10, 10, by = .05)
  for (rule in c("best", "product")) for (side in c("one-sided", "two-sided")) {
    tails <- function(center, sd = 1) {
      stats::pnorm(cut, center, sd, lower.tail = FALSE) + (side == "two-sided") * stats::pnorm(-cut, center, sd)
    }
    slope <- if (rule == "best") 1.5 else .55
    shared <- if (rule == "best") 0 else .5
    bias <- prior_weightfunction(side, if (side == "two-sided") .05 else .025, wf_fixed(c(1, 0)), model = selection_model(weight_rule = rule, group = "study"))
    fit <- bselmodel.mv(yi = y, V = .01 * (shared * outer(d$study, d$study, "==") + diag(1 - shared, 8)), random = ~ diag(1 + x | study),
                        data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(.25), prior_bias = bias,
                        prior_heterogeneity = prior_random(study = random_block(terms = list(intercept = point(0), x = point(slope / 10)))),
                        standardize_continuous_predictors = FALSE, chains = 1L, sample = 20L, burnin = 50L, adapt = 200L, seed = 1L,
                        silent = TRUE, convergence_checks = NULL)
    center <- 2.5 + slope * u
    if (rule == "best") {
      published <- 1 - (1 - tails(center)) * (1 - tails(rev(center)))
    } else {
      significant <- tails(outer(center, sqrt(shared) * u, "+"), sqrt(1 - shared))
      published <- drop((significant * significant[length(u):1, ]) %*% stats::dnorm(u)) * .05
    }
    inverse <- stats::dnorm(u) * .05 / published
    power <- stats::pnorm(-cut, center) + stats::pnorm(cut, center, lower.tail = FALSE)
    estimates <- as_zplot(fit)$zplot$estimates
    expect_equal(mean(estimates$weights), sum(inverse), tolerance = 1e-4)
    expect_equal(mean(estimates$EDR), sum(inverse * power) / sum(inverse), tolerance = 1e-4)
  }
})

test_that("retained sampling errors of large studies include rare contexts in the EDR and the curve", {
  point <- function(x) prior("point", list(x))
  cut <- stats::qnorm(.975)
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .05)), model = selection_model(known_sampling_variance = "condition",
                                                                                                other_random_effects = "integrate"))
  fit <- function(size, tau, allocation, effect, sample) {
    d <- data.frame(study = rep(1:2, each = size), y = .35 + rep_len(c(.01, .08, -.05, -.13, -.04, .13, .06, -.02), 2 * size))
    bselmodel(yi = y, sei = rep(.1, 2 * size), cluster = study, data = d, measure = "SMD", effect_direction = "positive", prior_effect = effect,
              prior_heterogeneity = point(tau), prior_heterogeneity_allocation = point(allocation), prior_bias = bias, chains = 1L,
              sample = sample, burnin = 50L, adapt = 200L, seed = 5L, silent = TRUE, convergence_checks = NULL)
  }
  # Independent estimates without heterogeneity
  a <- fit(6L, 0, .5, prior("normal", list(.35, .03)), 100L)
  z <- as_zplot(a)
  mean <- .analysis(a)$draws[, "mu_intercept"] / .1
  b <- stats::pnorm(cut, mean)
  mass <- 1 + 19 * b
  edr <- (1 - b + 20 * stats::pnorm(-cut, mean)) / mass
  expect_lt(max(abs(z$zplot$estimates$EDR - edr)), .02)
  expect_lt(abs(base::mean(z$zplot$estimates$EDR - edr)), .001)
  expect_lt(abs(base::mean(z$zplot$estimates$weights / mass^6) - 1), .05)
  curve <- function(from) prepare_plot(z, "zplot_lines", from = from, to = 3.5, by = .5, extrapolate = TRUE)$payload$curve
  start <- curve(.5)
  expect_equal(start$y[start$x >= 1.5], curve(1.5)$y, tolerance = 1e-10)
  expected <- vapply(start$x, function(x) stats::dnorm(x, mean) * (if (x < cut) 20 else 1) * mass^5, numeric(100))
  band <- .chart_hd(expected, c(.025, .975))
  expect_lt(max(abs(start$y / colMeans(expected) - 1), abs(start$y_lCI / band[1L, ] - 1), abs(start$y_uCI / band[2L, ] - 1)), .02)
  # Another discovery threshold than the publication cutoff
  threshold <- stats::qnorm(.95)
  tail <- 20 * (stats::pnorm(-threshold, mean) + b - stats::pnorm(threshold, mean)) + 1 - b
  expect_lt(max(abs(as_zplot(a, significance_level = threshold)$zplot$estimates$EDR - tail / mass)), .02)
  # Independent estimates with heterogeneity
  u <- seq(-9, 9, by = .02)
  inverse <- stats::dnorm(u) * .02 / (1 - .95 * stats::pnorm(cut, 3.5 + u, .25))
  power <- stats::pnorm(-cut, 3.5 + u, .25) + stats::pnorm(cut, 3.5 + u, .25, lower.tail = FALSE)
  estimates <- as_zplot(fit(8L, .025, 0, point(.35), 20L))$zplot$estimates
  expect_lt(abs(base::mean(estimates$EDR) - sum(inverse * power) / sum(inverse)), .002)
  expect_lt(abs(base::mean(estimates$weights) / sum(inverse)^8 - 1), .01)
  # Correlated estimates: importance sampling with 200,000 contexts gave .5245 and 448.2 (standard errors .0005 and .2)
  estimates <- as_zplot(fit(6L, .01, .5, point(.35), 20L))$zplot$estimates
  expect_lt(abs(base::mean(estimates$EDR) - .5245), .003)
  expect_lt(abs(12 * (base::mean(estimates$weights) - 1) / 448.2 - 1), .015)
})

test_that("weights of zero near the null include studies far from the cutoff", {
  point <- function(x) prior("point", list(x))
  cut <- stats::qnorm(.975)
  d <- data.frame(study = rep(1:4, each = 2), y = c(.21, -.08, .23, .03, .25, -.04, .27, -.01))
  fit <- function(heterogeneity, allocation, bias) {
    bselmodel(yi = y, sei = rep(.1, 8), cluster = study, data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(.05),
              prior_heterogeneity = point(heterogeneity), prior_heterogeneity_allocation = point(allocation), prior_bias = bias, chains = 1L,
              sample = 20L, burnin = 50L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  }
  u <- seq(-10, 10, by = .05)
  weight <- stats::dnorm(u) * .05
  # Best of two estimates with retained independent effects
  significant <- stats::pnorm(cut, .5 + .9 * u, lower.tail = FALSE)
  power <- significant + stats::pnorm(-cut, .5 + .9 * u)
  inverse <- outer(weight, weight) / (outer(significant, significant, "+") - outer(significant, significant))
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, 0)),
                               model = selection_model(weight_rule = "best", group = "study", estimate_random_effects = "condition"))
  estimates <- as_zplot(fit(.09, 0, bias))$zplot$estimates
  expect_equal(mean(estimates$weights), sum(inverse), tolerance = 1e-4)
  expect_equal(mean(estimates$EDR), sum(power * inverse) / sum(inverse), tolerance = 1e-4)
  # Retained errors with the same integrated effect: both estimates are significant if the one with the smaller error is.
  bias <- prior_weightfunction("one-sided", .025, wf_independent(point(0)),
                               model = selection_model(known_sampling_variance = "condition", other_random_effects = "integrate"))
  d$y <- c(.21, .32, .27, .39, .45, .26, .23, .34)
  estimates <- as_zplot(fit(.2, 1, bias))$zplot$estimates
  smaller <- 2 * weight * stats::pnorm(-u) / stats::pnorm(cut, .5 + u, 2, lower.tail = FALSE)
  expect_equal(mean(estimates$weights), sum(smaller), tolerance = 1e-3)
  expect_error(as_zplot(fit(.08, 1, bias)), "infinite", class = "RoBMA_zplot_integration_error")
  # Without heterogeneity, the retained errors determine the publication.
  expect_error(as_zplot(fit(0, 1, bias)), "infinite", class = "RoBMA_zplot_integration_error")
})

test_that("correlated estimates are published together less often than independent ones", {
  point <- function(x) prior("point", list(x))
  cut <- stats::qnorm(.975)
  fit <- function(size, bias, effect, random, heterogeneity, sample) {
    d <- data.frame(study = rep(1:2, each = size), y = .4 + rep_len(c(.01, .08, -.05, -.13, -.04, .13, .06, -.02), 2 * size))
    d$id <- seq_len(2 * size)
    d$group <- ceiling(d$id / 2)
    bselmodel.mv(yi = y, V = .01 * (.5 * outer(d$study, d$study, "==") + diag(.5, 2 * size)), random = random, data = d, measure = "SMD",
                 effect_direction = "positive", prior_effect = effect, prior_heterogeneity = heterogeneity, prior_bias = bias, chains = 1L,
                 sample = sample, burnin = 50L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  }
  # Retained sampling errors with one common factor, given which the estimates are independent
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .05)), model = selection_model(known_sampling_variance = "condition",
                                                                                                other_random_effects = "integrate"))
  sds <- prior_random(study = random_block(sd = point(0)), id = random_block(sd = point(.03)))
  a <- fit(5L, bias, prior("normal", list(.45, .01)), list(~ 1 | study, ~ 1 | id), sds, 200L)
  z <- as_zplot(a)
  mean <- .analysis(a)$draws[, "mu_intercept"] / .1
  u <- seq(-9, 9, by = .1)
  weight <- stats::dnorm(u) * .1
  at <- c(1, 2.5, 3.5)
  expected <- vapply(mean, function(m) {
    context <- outer(sqrt(.5) * u, sqrt(.5) * u, "+") + m
    inverse <- 1 / (1 - .95 * stats::pnorm(cut, context, .3))
    power <- stats::pnorm(-cut, context, .3) + stats::pnorm(cut, context, .3, lower.tail = FALSE)
    one <- drop(weight %*% inverse)
    rest <- weight * one^4
    curve <- vapply(at, function(x) sum(rest * weight %*% (inverse * stats::dnorm(x, context, .3))), numeric(1))
    c(sum(rest * one), sum(rest * weight %*% (inverse * power)), curve)
  }, numeric(5))
  expect_lt(abs(base::mean(z$zplot$estimates$EDR - expected[2L, ] / expected[1L, ])), .003)
  expect_lt(abs(base::mean(z$zplot$estimates$weights) / base::mean(expected[1L, ]) - 1), .01)
  curve <- prepare_plot(z, "zplot_lines", from = 1, to = 3.5, by = .5, extrapolate = TRUE)$payload$curve
  curve <- curve[match(at, curve$x), ]
  band <- .chart_hd(t(expected[3:5, ]), c(.025, .975))
  expect_lt(max(abs(curve$y / rowMeans(expected[3:5, ]) - 1)), .02)
  expect_lt(max(abs(curve$y_lCI / band[1L, ] - 1), abs(curve$y_uCI / band[2L, ] - 1)), .06)
  # Three groups of two estimates in each study: a grid of the three retained effects gave .2775 and 3121.9.
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .1)), model = selection_model())
  sds <- prior_random(study = random_block(sd = point(.1)), group = random_block(sd = point(.1)), id = random_block(sd = point(.05)))
  actual <- conducted_summary(fit(6L, bias, point(.3), list(~ 1 | study, ~ 1 | group, ~ 1 | id), sds, 100L))
  expect_conducted(actual, c(EDR = .2775, missing = 3121.9), .02)
  expect_lt(abs(actual[["EDR"]] - .2775), .003)
  # Two-sided weights of zero with retained effects that vary much
  bias <- prior_weightfunction("two-sided", .05, wf_fixed(c(1, 0)), model = selection_model(estimate_random_effects = "condition"))
  estimates <- as_zplot(fit(2L, bias, point(0), ~ 1 | id, point(.3), 10L))$zplot$estimates
  x <- seq(-24, 24, by = .2)
  g <- seq(-9, 9, by = .2)
  context <- outer(x, sqrt(.5) * g, "+")
  significant <- stats::pnorm(cut, context, sqrt(.5), lower.tail = FALSE) + stats::pnorm(-cut, context, sqrt(.5))
  published <- tcrossprod(sweep(significant, 2L, sqrt(stats::dnorm(g) * .2), "*"))
  weight <- stats::dnorm(x, 0, 3) * .2
  inverse <- outer(weight, weight) / published
  power <- stats::pnorm(cut, x, lower.tail = FALSE) + stats::pnorm(-cut, x)
  expect_equal(estimates$weights, rep(sum(inverse), 10L), tolerance = .02)
  expect_equal(estimates$EDR, rep(sum(inverse * power) / sum(inverse), 10L), tolerance = .02)
})

test_that("studies with several groups of correlated estimates go missing together", {
  point <- function(x) prior("point", list(x))
  cut <- stats::qnorm(.975)
  fit <- function(correlation, effect, random, heterogeneity, sample, ...) {
    size <- nrow(correlation)
    d <- data.frame(study = rep(1:2, each = size), id = seq_len(2 * size), y = .4 + rep_len(c(.01, .08, -.05, -.13, -.04, .13, .06, -.02), 2 * size))
    d$group <- ceiling(d$id / 3)
    bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .05)), model = selection_model(...))
    bselmodel.mv(yi = y, V = .01 * kronecker(diag(2), correlation), random = random, data = d, measure = "SMD", effect_direction = "positive",
                 prior_effect = effect, prior_heterogeneity = heterogeneity, prior_bias = bias, chains = 1L, sample = sample, burnin = 50L,
                 adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  }
  # Retained errors: one independent estimate and two groups of three estimates
  group <- c(1, 2, 2, 2, 3, 3, 3)
  correlation <- outer(group, group, "==") * c(0, .5, .7)[group]
  diag(correlation) <- 1
  sds <- prior_random(study = random_block(sd = point(0)), id = random_block(sd = point(.03)))
  a <- fit(correlation, prior("normal", list(.45, .02)), list(~ 1 | study, ~ 1 | id), sds, 200L, known_sampling_variance = "condition",
           other_random_effects = "integrate")
  u <- seq(-9, 9, by = .1)
  weight <- stats::dnorm(u) * .1
  expected <- vapply(.analysis(a)$draws[, "mu_intercept"] / .1, function(m) {
    block <- function(size, shared) {
      context <- outer(sqrt(1 - shared) * u, sqrt(shared) * u, "+") + m
      inverse <- 1 / (1 - .95 * stats::pnorm(cut, context, .3))
      power <- stats::pnorm(-cut, context, .3) + stats::pnorm(cut, context, .3, lower.tail = FALSE)
      one <- drop(weight %*% inverse)
      c(sum(weight * one^size), size * sum(weight * one^(size - 1) * drop(weight %*% (inverse * power))))
    }
    parts <- cbind(block(1, 0), block(3, .5), block(3, .7))
    c(prod(parts[1L, ]), sum(parts[2L, ] / parts[1L, ]) / 7)
  }, numeric(2))
  estimates <- as_zplot(a)$zplot$estimates
  expect_lt(abs(mean(estimates$EDR - expected[2L, ])), .004)
  expect_lt(abs(mean(estimates$weights) / mean(expected[1L, ]) - 1), .02)
  # Default setting: three groups of three estimates with retained group effects
  sds <- prior_random(group = random_block(sd = point(.1)), id = random_block(sd = point(.05)))
  estimates <- as_zplot(fit(diag(.9, 9) + .1, point(.35), list(~ 1 | group, ~ 1 | id), sds, 200L))$zplot$estimates
  x <- seq(-5.5, 12.5, by = .25)
  factor <- seq(-8, 8, by = .25)
  published <- (1 - .95 * stats::pnorm(cut, outer(x, sqrt(.1) * factor, "+"), sqrt(1.15)))^3
  pairs <- published[rep(seq_along(x), length(x)), ] * published[rep(seq_along(x), each = length(x)), ]
  weight <- stats::dnorm(x, 3.5) * .25
  inverse <- outer(c(outer(weight, weight)), weight) / (pairs %*% (t(published) * stats::dnorm(factor) * .25))
  power <- stats::pnorm(-cut, x, sqrt(1.25)) + stats::pnorm(cut, x, sqrt(1.25), lower.tail = FALSE)
  expect_lt(abs(mean(estimates$EDR) - sum(inverse %*% power) / sum(inverse)), .004)
  expect_lt(abs(mean(estimates$weights) / sum(inverse) - 1), .02)
})

test_that("the number of integration points does not bias the average over draws", {
  point <- function(x) prior("point", list(x))
  d <- data.frame(study = rep(1:2, each = 8), id = 1:16, y = .4 + .02 * rep_len(c(-1, 1, 0), 16))
  sds <- prior_random(study = random_block(sd = point(.05)), id = random_block(sd = point(.05)))
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .1)), model = selection_model(known_sampling_variance = "condition",
                                                                                               other_random_effects = "integrate"))
  a <- bselmodel.mv(yi = y, V = .01 * kronecker(diag(2), .5 + diag(.5, 8)), random = list(~ 1 | study, ~ 1 | id), data = d,
                    measure = "SMD", effect_direction = "positive", prior_effect = point(.4), prior_heterogeneity = sds, prior_bias = bias,
                    chains = 1L, sample = 50L, burnin = 50L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  # Importance sampling of 200000 studies gives .5708 (standard error .0003). Draws that stopped when their own points
  # agreed gave an average that was .013 larger.
  expect_lt(abs(mean(as_zplot(a)$zplot$estimates$EDR) - .5708), .005)
})

test_that("the integration of a draw does not depend on the other draws", {
  set.seed(1)
  d <- data.frame(study = rep(1:4, each = 4), id = 1:16, x1 = round(stats::rnorm(16), 2), x2 = round(stats::rnorm(16), 2),
                  se = rep_len(c(.08, .22, .13, .17, .25, .1), 16), y = .3 + rep_len(c(.1, -.15, .25, 0, .05), 16))
  a <- bselmodel.mv(yi = y, V = outer(d$se, d$se) * (.5 * outer(d$study, d$study, "==") + diag(.5, 16)),
                    random = list(~ diag(1 + x1 + x2 | study), ~ 1 | id), data = d, measure = "SMD", effect_direction = "positive",
                    chains = 1L, sample = 50L, burnin = 200L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  conducted <- function(rows) .z_conducted(.analysis(a), rows, set_selection_likelihood_control(), stats::qnorm(.975))
  all <- conducted(1:50)
  expect_true(all(is.finite(all)))
  expect_equal(conducted(c(3L, 20L, 41L)), all[c(3L, 20L, 41L), ], tolerance = 1e-10)
  expect_equal(conducted(7L), all[7L, , drop = FALSE], tolerance = 1e-10)
  # Two retained errors per study, with a narrow z score given the errors in some of the draws
  d <- d[c(1, 2, 5, 6, 9, 10, 13, 14), ]
  d$id <- seq_len(8)
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .1)), model = selection_model(known_sampling_variance = "condition",
                                                                                               other_random_effects = "integrate"))
  a <- bselmodel.mv(yi = y, V = outer(d$se, d$se) * (.5 * outer(d$study, d$study, "==") + diag(.5, 8)),
                    random = list(~ 1 | study, ~ 1 | id), data = d, measure = "SMD", effect_direction = "positive",
                    prior_heterogeneity = prior_random(sd = prior("normal", list(0, .2), list(0, Inf))), prior_bias = bias,
                    chains = 1L, sample = 60L, burnin = 200L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  all <- conducted(1:60)
  some <- seq(1L, 60L, by = 4L)
  expect_equal(do.call(rbind, lapply(some, conducted)), all[some, ], tolerance = 1e-10)
  # Draws with different numbers of common factors keep their covariances.
  covariance <- aperm(array(c(tcrossprod(c(1, 1, 1, 1)) + diag(.01, 4), diag(4), 1e-6 * tcrossprod(c(1, 1, 0, 0)) + tcrossprod(c(0, 0, 1, 2))),
                            c(4, 4, 3)), c(3, 1, 2))
  slopes <- cbind(1, c(1, -1, .5, 2, 0), c(0, 1, -2, .3, 1)) / c(.08, .22, .13, .17, .25)
  slopes <- aperm(array(c(.01 * tcrossprod(slopes), .01 * tcrossprod(slopes[, 1])), c(5, 5, 2)), c(3, 1, 2))
  for (x in list(list(covariance, matrix(.1, 3, 4)), list(slopes, matrix(1, 2, 5)))) {
    groups <- .common_factors(x[[1]], x[[2]])
    size <- ncol(x[[2]])
    expect_setequal(unlist(lapply(groups, `[[`, "draws")), seq_len(nrow(x[[2]])))
    for (group in groups) for (i in seq_along(group$draws)) {
      loadings <- cbind(vapply(group$factors, function(x) x$loading[i, ], numeric(size)), matrix(group$root[i, , ], size))
      expect_equal(tcrossprod(loadings), x[[1]][group$draws[i], , ], tolerance = 1e-8)
    }
  }
})

test_that("weights of zero include studies with three estimates and estimates without integrated variation", {
  point <- function(x) prior("point", list(x))
  cut <- stats::qnorm(.975)
  y <- c(.21, .32, .27, .39, .45, .26, .23, .34, .31, .28, .24, .36)
  d <- data.frame(study = rep(1:4, each = 3), y = y)
  fit <- function(effect, heterogeneity, allocation, rule, ...) {
    bias <- prior_weightfunction("one-sided", .025, wf_independent(point(0)), model = selection_model(weight_rule = rule, group = "study", ...))
    bselmodel(yi = y, sei = rep(.1, 12), cluster = study, data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(effect),
              prior_heterogeneity = point(heterogeneity), prior_heterogeneity_allocation = point(allocation), prior_bias = bias, chains = 1L,
              sample = 50L, burnin = 50L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  }
  # Retained errors with the same integrated effect: all estimates are significant if the one with the smallest error is.
  estimates <- as_zplot(fit(.25, .2, 1, "product", known_sampling_variance = "condition", other_random_effects = "integrate"))$zplot$estimates
  u <- seq(-12, 12, by = .02)
  inverse <- 3 * stats::dnorm(u) * stats::pnorm(-u)^2 * .02 / stats::pnorm(cut, 2.5 + u, 2, lower.tail = FALSE)
  expect_lt(abs(mean(estimates$weights) / sum(inverse) - 1), .02)
  expect_true(all(estimates$weights > 1))
  # Best of three estimates near the null with retained independent effects
  estimates <- as_zplot(fit(0, .1, 0, "best", estimate_random_effects = "condition"))$zplot$estimates
  u <- seq(-9, 9, by = .2)
  weight <- stats::dnorm(u) * .2
  significant <- stats::pnorm(cut, u, lower.tail = FALSE)
  either <- function(x, y) outer(x, y, "+") - outer(x, y)
  inverse <- outer(outer(weight, weight), weight) / either(either(significant, significant), significant)
  power <- significant + stats::pnorm(-cut, u)
  expect_lt(abs(mean(estimates$EDR) - sum(inverse * power) / sum(inverse)), .004)
  expect_lt(abs(mean(estimates$weights) / sum(inverse) - 1), .02)
  # The first estimate of each pair has no integrated variation, and its retained error decides about its publication.
  d <- data.frame(study = rep(1:4, each = 2), x = rep(0:1, 4), y = y[1:8])
  bias <- prior_weightfunction("one-sided", .025, wf_independent(point(0)),
                               model = selection_model(known_sampling_variance = "condition", other_random_effects = "integrate",
                                                       weight_rule = "best", group = "study"))
  a <- bselmodel.mv(yi = y, V = rep(.01, 8), random = ~ diag(1 + x | study), data = d, measure = "SMD", effect_direction = "positive",
                    prior_effect = point(.25), prior_bias = bias, standardize_continuous_predictors = FALSE,
                    prior_heterogeneity = prior_random(study = random_block(terms = list(intercept = point(0), x = point(.2)))), chains = 1L,
                    sample = 50L, burnin = 50L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  estimates <- as_zplot(a)$zplot$estimates
  u <- seq(-12, 12, by = .02)
  weight <- stats::dnorm(u) * .02
  below <- stats::pnorm(cut, 2.5)
  second <- stats::pnorm(cut, 2.5 + u, 2, lower.tail = FALSE)
  mass <- 1 - below + below * sum(weight / second)
  first <- 1 - below + stats::pnorm(-cut, 2.5) * sum(weight / second)
  other <- sum(weight * (second + stats::pnorm(-cut, 2.5 + u, 2)) * (1 - below + below / second))
  expect_equal(mean(estimates$weights), mass, tolerance = .005)
  expect_equal(mean(estimates$EDR), (first + other) / (2 * mass), tolerance = .005)
})

test_that("the growth of the conducted studies uses the least favorable estimates", {
  growth <- function(best, root, limit) {
    root <- as.matrix(root)
    .conducted_growth(cbind(0, 1), best, array(root, c(1L, dim(root))), array(diag(nrow(root)), c(1L, nrow(root), nrow(root))), limit)
  }
  # Slopes of opposite signs cancel in the best average, which leaves the intercept.
  expect_equal(growth(TRUE, cbind(.68, 4 * c(-1, .3, 1)), .5), .68^2, tolerance = 1e-6)
  # Only the estimates with slopes of the same sign become unpublishable together.
  expect_equal(growth(FALSE, .25 * rep(c(-1, 1), 4), .3), 4 * .25^2, tolerance = 1e-6)
  expect_equal(growth(FALSE, .25 * rep(c(-1, 1, 1, 1), length.out = 7), .3), 5 * .25^2, tolerance = 1e-6)
})

test_that("each bias branch keeps its own selection rule and publication units", {
  point <- function(x) prior("point", list(x))
  cut <- stats::qnorm(.975)
  branch <- function(weight, rule) {
    prior_weightfunction("one-sided", .025, wf_fixed(c(1, weight)), model = selection_model(weight_rule = rule, group = "study"))
  }
  d <- conducted_data()
  fit <- RoBMA(yi = y, sei = se, cluster = study, data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(.2),
               prior_effect_null = NULL, prior_heterogeneity = point(.1), prior_heterogeneity_null = NULL,
               prior_heterogeneity_allocation = point(.5), prior_bias = list(branch(.2, "product"), branch(.1, "best")), prior_bias_null = NULL,
               chains = 1L, sample = 100L, burnin = 50L, adapt = 200L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  terms <- .z_conducted(a, 1:100, set_selection_likelihood_control(), cut)
  u <- seq(-9, 9, by = .02)
  shared <- .1 * sqrt(.5)
  nonsignificant <- vapply(d$se, function(se) stats::pnorm(cut * se, .2 + shared * u, sqrt(shared^2 + se^2)), u)
  power <- 1 - nonsignificant + vapply(d$se, function(se) stats::pnorm(-cut * se, .2 + shared * u, sqrt(shared^2 + se^2)), u)
  # The product publishes estimates separately and the best result publishes studies.
  joint <- vapply(d$study, function(i) apply(nonsignificant[, d$study == i], 1L, prod), u)
  expected <- vapply(list(1 / (1 - .8 * nonsignificant), 1 / (1 - .9 * joint)), function(inverse) {
    .02 * c(sum(stats::dnorm(u) * inverse), sum(stats::dnorm(u) * inverse * power)) / nrow(d)
  }, numeric(2))
  rule <- a$selection$best[a$draws[, "bias_indicator"]]
  expect_true(any(rule) && !all(rule))
  expect_equal(terms, t(expected[, 1L + rule]), tolerance = 1e-4)
})

test_that("the default number of draws depends on joint publication and curves do not depend on the workers", {
  fit <- conducted_fit("cluster", 1500L)
  expect_length(as_zplot(fit)$zplot$estimates$EDR, 1500L)
  fit <- conducted_fit("cluster", 1500L, weight_rule = "best", group = "study")
  z <- as_zplot(fit)
  expect_length(z$zplot$estimates$EDR, 1000L)
  draws <- function(extrapolate) {
    prepare_plot(z, "zplot_lines", from = 1, to = 2, by = 1, extrapolate = extrapolate, plot_ci = FALSE)$payload$target$draws
  }
  expect_identical(c(draws(TRUE), draws(FALSE)), c(1000L, 1500L))
  curve <- function(parallel) {
    prepare_plot(z, "zplot_lines", from = -3, to = 5, by = .5, extrapolate = TRUE, max_samples = 20L, parallel = parallel, cores = 2)$payload$curve
  }
  expect_equal(curve(TRUE), curve(FALSE), tolerance = 1e-12)
})

test_that("precise and imprecise groups of correlated estimates go missing together", {
  point <- function(x) prior("point", list(x))
  se <- c(.03, .12, .12)
  size <- c(2, 4, 4)
  data <- data.frame(group = rep(1:3, size), id = 1:10, se = rep(se, size), y = .45 + c(.01, .08, -.05, -.13, -.04, .13, .06, -.02, .03, .1))
  fit <- bselmodel.mv(yi = y, V = outer(data$se, data$se) * (.1 + .9 * diag(10)), random = list(~ 1 | group, ~ 1 | id), data = data, measure = "SMD",
    prior_effect = point(.45), prior_heterogeneity = prior_random(group = random_block(sd = point(.12)), id = random_block(sd = point(.06))),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .05))), effect_direction = "positive",
    chains = 1L, sample = 60L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  estimates <- as_zplot(fit)$zplot$estimates
  # Integral over the effects of the groups, and over the common sampling error within the publication probability
  u <- seq(-7, 7, by = .35)
  cut <- stats::qnorm(.975)
  published <- lapply(1:3, function(j) {
    center <- outer((.45 + .12 * u) / se[j], sqrt(.1) * u, "+")
    (.05 + .95 * stats::pnorm(cut, center, sqrt((.06 / se[j])^2 + .9), lower.tail = FALSE))^size[j]
  })
  probability <- 0
  for (q in seq_along(u)) {
    probability <- probability + stats::dnorm(u[q]) * .35 * outer(outer(published[[1L]][, q], published[[2L]][, q]), published[[3L]][, q])
  }
  p <- stats::dnorm(u) * .35
  conducted <- outer(outer(p, p), p) / probability
  tail <- 0
  for (j in 1:3) {
    sd <- sqrt((.06 / se[j])^2 + 1)
    power <- stats::pnorm(-cut, (.45 + .12 * u) / se[j], sd) + stats::pnorm(cut, (.45 + .12 * u) / se[j], sd, lower.tail = FALSE)
    tail <- tail + size[j] / 10 * sum(apply(conducted, j, sum) * power)
  }
  expect_lt(abs(mean(estimates$EDR) - tail / sum(conducted)), .005)
  expect_lt(abs(mean(estimates$weights) / sum(conducted) - 1), .01)
})

test_that("rare z scores with many missing studies stay in the extrapolated curve", {
  point <- function(x) prior("point", list(x))
  data <- data.frame(study = rep(1:2, each = 4), id = 1:8, y = .72 + c(.01, .08, -.05, -.13, -.04, .13, .06, -.02))
  fit <- bselmodel.mv(yi = y, V = .01 * (.7 * outer(data$study, data$study, "==") + .3 * diag(8)), random = list(~ 1 | study, ~ 1 | id), data = data, measure = "SMD",
    prior_effect = point(.55), prior_heterogeneity = prior_random(study = random_block(sd = point(0)), id = random_block(sd = point(0))), effect_direction = "positive",
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .025)), model = selection_model(known_sampling_variance = "condition", other_random_effects = "integrate")),
    chains = 1L, sample = 60L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  grid <- c(-.5, 0, .5, 1, 1.5, 3, 5)
  control <- set_selection_likelihood_control()
  curve <- .z_conducted(a, 1:60, control, grid = grid)
  cut <- stats::qnorm(.975)
  q <- seq(-9, 9, by = .01)
  expected <- vapply(grid, function(z) {
    others <- (1 + (1 / .025 - 1) * stats::pnorm(cut, 5.5 + sqrt(.7) * q, sqrt(.3)))^3
    sum(stats::dnorm(q) * .01 * stats::dnorm(z, 5.5 + sqrt(.7) * q, sqrt(.3)) * others) / if (z < cut) .025 else 1
  }, 0)
  expect_lt(max(abs(colMeans(curve) / expected - 1)), .05)
  expect_equal(curve[7, , drop = FALSE], .z_conducted(a, 7L, control, grid = grid))
})

test_that("large publications selected for their best result have an unbiased average EDR", {
  point <- function(x) prior("point", list(x))
  data <- data.frame(study = 1, id = 1:9, se = .1, y = .18 + c(.01, .08, -.05, -.13, -.04, .13, .06, -.02, .03))
  fit <- bselmodel.mv(yi = y, V = .01 * diag(9), random = ~ 1 | id, data = data, measure = "SMD",
    prior_effect = point(.18), prior_heterogeneity = point(0), effect_direction = "positive",
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .02)),
      model = selection_model(known_sampling_variance = "condition", weight_rule = "best", group = "study")),
    chains = 1L, sample = 250L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  estimates <- as_zplot(fit)$zplot$estimates
  # Publications without a significant estimate go missing
  below <- stats::pnorm(stats::qnorm(.975) - 1.8)
  opposite <- stats::pnorm(-stats::qnorm(.975) - 1.8)
  mass <- 1 + (1 / .02 - 1) * below^9
  tail <- 1 - below + opposite * (1 + (1 / .02 - 1) * below^8)
  expect_lt(abs(mean(estimates$EDR) - tail / mass), .005)
  expect_lt(abs(mean(estimates$weights) / mass - 1), .01)
})

test_that("positive weights near the null never give an infinite number of studies", {
  point <- function(x) prior("point", list(x))
  data <- data.frame(study = rep(1:4, each = 2), id = 1:8, se = rep(c(.08, .12), 4), y = c(.09, .16, .03, -.05, .04, .21, .14, .06))
  weight <- .1
  for (sides in c("one-sided", "two-sided")) {
    fit <- bselmodel(yi = y, sei = se, cluster = study, data = data, measure = "SMD", prior_effect = point(.01), prior_heterogeneity = point(0),
      effect_direction = "positive", prior_bias = prior_weightfunction(sides, if (sides == "one-sided") .025 else .05, wf_fixed(c(1, weight)),
        model = selection_model(known_sampling_variance = "condition", other_random_effects = "integrate")),
      chains = 1L, sample = 25L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL)
    estimates <- as_zplot(fit)$zplot$estimates
    center <- .01 / c(.08, .12)
    above <- stats::pnorm(stats::qnorm(.975), center, lower.tail = FALSE)
    opposite <- stats::pnorm(-stats::qnorm(.975), center)
    low <- if (sides == "one-sided") 1 / weight else 1
    mass <- above + opposite * low + (1 - above - opposite) / weight
    tail <- mean((above + opposite * low) * rev(mass)) / prod(mass)
    expect_lt(abs(mean(estimates$EDR) / tail - 1), .05)
    expect_lt(abs(mean(estimates$weights) / prod(mass) - 1), .01)
  }
})

test_that("the number of points does not bias the EDR of best results with estimated effects", {
  point <- function(x) prior("point", list(x))
  data <- data.frame(study = rep(1:4, c(6, 1, 1, 1)), id = 1:9, se = rep(c(.1, .035, .04, .05), c(6, 1, 1, 1)),
                     y = .195 + c(.01, .08, -.05, -.13, -.04, .13, -.03, .04, .01))
  fit <- bselmodel.mv(yi = y, V = diag(data$se^2), random = ~ 1 | id, data = data, measure = "SMD",
    prior_effect = prior("normal", list(.195, .01)), prior_heterogeneity = point(0), effect_direction = "positive",
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .02)),
      model = selection_model(known_sampling_variance = "condition", weight_rule = "best", group = "study")),
    chains = 1L, sample = 400L, burnin = 200L, adapt = 200L, seed = 5L, silent = TRUE, convergence_checks = NULL)
  estimates <- as_zplot(fit)$zplot$estimates
  mu <- .analysis(fit)$draws[, "mu_intercept"]
  cut <- stats::qnorm(.975)
  mass <- tail <- 0
  for (j in 1:4) {
    m <- c(6, 1, 1, 1)[j]
    x <- mu / c(.1, .035, .04, .05)[j]
    below <- stats::pnorm(cut - x)
    mass <- mass + m * (1 + (1 / .02 - 1) * below^m)
    tail <- tail + m * (1 - below + stats::pnorm(-cut - x) * (1 + (1 / .02 - 1) * below^(m - 1)))
  }
  expect_lt(abs(mean(estimates$EDR) - mean(tail / mass)), .003)
  expect_lt(abs(mean(estimates$weights) * 9 / mean(mass) - 1), .005)
})

test_that("discoveries of unpublished best results do not bias the EDR", {
  data <- data.frame(study = 1, id = 1:8, se = .1, y = .3 + c(.01, .08, -.05, -.13, -.04, .13, .06, -.02))
  fit <- bselmodel.mv(yi = y, V = .01 * diag(8), random = ~ 1 | id, data = data, measure = "SMD",
    prior_effect = prior("normal", list(.3, .01)), prior_heterogeneity = prior("point", list(0)), effect_direction = "positive",
    prior_bias = prior_weightfunction("one-sided", .001, wf_fixed(c(1, .02)),
      model = selection_model(known_sampling_variance = "condition", weight_rule = "best", group = "study")),
    chains = 1L, sample = 400L, burnin = 100L, adapt = 100L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  estimates <- as_zplot(fit)$zplot$estimates
  x <- .analysis(fit)$draws[, "mu_intercept"] / .1
  publication <- stats::qnorm(.999)
  discovery <- stats::qnorm(.975)
  below <- stats::pnorm(publication, x)
  lower <- stats::pnorm(-discovery, x)
  mass <- 1 + (1 / .02 - 1) * below^8
  tail <- lower + stats::pnorm(discovery, x, lower.tail = FALSE) + (1 / .02 - 1) * below^7 * (lower + below - stats::pnorm(discovery, x))
  expect_lt(abs(mean(estimates$EDR - tail / mass)), .003)
})

test_that("rare discoveries are found for every draw and in both directions", {
  point <- function(x) prior("point", list(x))
  conducted <- function(y, se, prior_effect, side, weight, limit, draws, tolerance = .005, step = if (side == "one-sided") .025 else .05) {
    data <- data.frame(study = rep(seq_len(length(y) / 2), each = 2), se = se, y = y)
    fit <- bselmodel(yi = y, sei = se, cluster = study, data = data, measure = "SMD", prior_effect = prior_effect,
      prior_heterogeneity = point(0), effect_direction = "positive", prior_bias = prior_weightfunction(side, step,
        wf_fixed(c(1, weight)), model = selection_model(known_sampling_variance = "condition", other_random_effects = "integrate")),
      chains = 1L, sample = draws, burnin = 100L, adapt = 100L, seed = 5L, silent = TRUE, convergence_checks = NULL)
    plot <- as_zplot(fit, significance_level = limit, integration_control = set_selection_likelihood_control(relative_tolerance = tolerance))
    x <- outer(.analysis(fit)$draws[, "mu_intercept"], 1 / data$se)
    cut <- stats::qnorm(step / (if (side == "one-sided") 1 else 2), lower.tail = FALSE)
    below <- stats::pnorm(-cut, x)
    lower <- stats::pnorm(-limit, x)
    upper <- stats::pnorm(limit, x, lower.tail = FALSE)
    one <- side == "one-sided"
    missing <- 1 + (1 / weight - 1) * (stats::pnorm(cut, x) - if (one) 0 else below)
    expect_no_error(summary(plot))
    # Discoveries below the cutoff of publication
    unpublished <- if (limit < cut) stats::pnorm(cut, x) - stats::pnorm(limit, x) + if (one) 0 else lower - below else 0
    list(EDR = plot$zplot$estimates$EDR, reference = rowMeans((upper + lower / (if (one) weight else 1) + (1 / weight - 1) * unpublished) / missing))
  }
  se <- rep(c(.08, .12), 4)
  y <- .01 + c(.01, .08, -.05, -.13, -.04, .13, .06, -.02)
  for (tolerance in c(.005, .01)) {
    strict <- conducted(y, se, prior("normal", list(.01, .05)), "two-sided", .05, stats::qnorm(.9995), 40L, tolerance)
    expect_lt(max(abs(strict$EDR / strict$reference - 1)), .05)
  }
  # Estimates in the opposite direction are published rarely, so that few of them stand for many conducted studies.
  opposite <- conducted(c(.08, .15, .02, -.06), rep(.1, 4), prior("normal", list(.07, .01)), "one-sided", .02, stats::qnorm(.975), 60L)
  expect_lt(abs(mean(1 / opposite$EDR) / mean(1 / opposite$reference) - 1), .03)
  # Most discoveries are between the two cutoffs.
  between <- conducted(c(.11, .18, .05, -.03), rep(.1, 4), prior("normal", list(.1, .01)), "two-sided", .02, stats::qnorm(.99375), 200L, step = .01)
  expect_lt(max(abs(between$EDR / between$reference - 1)), .2)
  expect_lt(abs(mean(1 / between$EDR) / mean(1 / between$reference) - 1), .02)
  # One direction has almost no discoveries.
  negative <- conducted(c(-.1925, -.1175, -.2225, -.38), rep(c(.03, .15), 2), prior("normal", list(-.2, .02)), "two-sided", .2, stats::qnorm(.975), 50L, 1e-4)
  expect_lt(max(abs(negative$EDR / negative$reference - 1)), 1e-4)
  # Both ends of an interval of discoveries are far below the z scores of a precise estimate.
  strong <- conducted(c(.26, .33, .23, .15), rep(c(.025, .15), 2), prior("normal", list(.25, .02)), "two-sided", .2, stats::qnorm(.975), 50L, 1e-4, step = .01)
  expect_lt(max(abs(strong$EDR / strong$reference - 1)), 1e-3)
  # The opposite direction has a probability that rounds to zero.
  strong <- conducted(c(.38, .45, .35, .27), rep(c(.01, .15), 2), prior("normal", list(.37, .02)), "two-sided", .05, stats::qnorm(.975), 100L, 1e-4, step = .002)
  expect_lt(max(abs(strong$EDR / strong$reference - 1)), 1e-3)
})
