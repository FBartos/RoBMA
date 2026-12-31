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
  expect_equal(conducted_summary(conducted_fit("mv")), expected, tolerance = .01)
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
  # The unit follows from the model, also at draws without heterogeneity between the studies.
  a <- .analysis(fit)
  expect_equal(lengths(.publication_units(a, FALSE)), rep(3L, 4L))
})

test_that("selection on the sampling errors and on the best result counts whole publications", {
  d <- conducted_data()
  fit <- conducted_fit("none", 500L, known_sampling_variance = "condition")
  expected <- conducted_reference(d$se, as.list(1:12), d$se, rep(sqrt(.13), 12))
  expect_equal(conducted_summary(fit), expected, tolerance = .015)
  z <- as_zplot(fit)
  curve <- prepare_plot(z, "zplot_lines", from = -15, to = 20, by = .1, extrapolate = TRUE)$payload$curve
  expect_equal(sum(curve$y) * .1, 1 + expected[["missing"]] / 12, tolerance = .015)

  # A publication without a significant estimate is published with probability .2.
  fit <- conducted_fit("none", 20L, weight_rule = "best", group = "study")
  nonsignificant <- stats::pnorm(stats::qnorm(.975) * d$se, .2, sqrt(.13 + d$se^2))
  published <- 1 - .8 * vapply(split(nonsignificant, d$study), prod, numeric(1))
  expect_equal(conducted_summary(fit)[["missing"]], sum(3 / published) - 12, tolerance = 1e-4)
})

test_that("exempt estimates are never missing and draws do not use the stream of the user", {
  d <- conducted_data()
  point <- function(x) prior("point", list(x))
  fit <- function(exempt) {
    bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .2)), model = selection_model(known_sampling_variance = "condition"))
    bselmodel(yi = d$y, sei = d$se, measure = "SMD", effect_direction = "positive", prior_effect = point(.2), prior_bias = bias,
              prior_heterogeneity = point(.3), bias_exempt = exempt, chains = 1L, sample = 20L, burnin = 50L, adapt = 200L,
              seed = 1L, silent = TRUE, convergence_checks = NULL)
  }
  a <- .analysis(fit(rep(c(TRUE, FALSE), c(6L, 6L))))
  set.seed(2)
  before <- .Random.seed
  first <- .z_conducted(a, 1:20, threshold = stats::qnorm(.975))
  expect_identical(.Random.seed, before)
  set.seed(1)
  expect_identical(.z_conducted(a, 1:20, threshold = stats::qnorm(.975)), first)
  expected <- conducted_reference(d$se[7:12], as.list(1:6), d$se[7:12], rep(.3, 6))
  expect_equal(12 * (mean(first[, 1L]) - 1), expected[["missing"]], tolerance = .02)
})
