# All pairwise contrasts of two studies with three arms
.arm_contrasts <- function() {
  arms <- matrix(c(-1, 1, 0, -1, 0, 1, 0, -1, 1), 3, byrow = TRUE)
  effects <- c(.1, -.2, .3, .15, .05, -.1)
  list(y = c(arms %*% effects[1:3], arms %*% effects[4:6]), V = kronecker(diag(2), arms %*% diag(c(.02, .03, .025)) %*% t(arms)),
       data = data.frame(id = 1:6, b = rep(c(1, 0, -1), 2), c = rep(c(0, 1, 1), 2)))
}

test_that("redundant estimates that make the posterior improper are refused", {
  d <- .arm_contrasts()
  half <- function(distribution, parameters) prior(distribution, parameters, list(0, Inf))
  declare <- function(..., rows = 1:6, y = d$y, f = brma.mv) {
    f(yi = y[rows], V = d$V[rows, rows], data = d$data[rows, ], random = ~ 1 | id, measure = "GEN", prior_unit_information_sd = 1,
      standardize_continuous_predictors = FALSE, only_priors = TRUE, silent = TRUE, ...)
  }
  refused <- function(...) expect_error(declare(...), "redundant", class = "RoBMA_input_error")
  proper <- function(...) expect_s3_class(declare(...), "only_priors.brma")
  normal <- half("normal", list(0, .5))
  refused(prior_heterogeneity = normal)
  refused(prior_heterogeneity = normal, mods = ~ 0 + b + c)
  refused(prior_heterogeneity = half("cauchy", list(0, .5)))
  # two redundant estimates, the density next to zero is of the order tau
  refused(prior_heterogeneity = prior("gamma", list(2, 5)), mods = ~ 0 + b + c)
  proper(prior_heterogeneity = prior("gamma", list(3, 5)), mods = ~ 0 + b + c)
  proper(prior_heterogeneity = prior("invgamma", list(1, .15)))
  # the effect explains the constraint of a single study unless it is excluded
  proper(prior_heterogeneity = normal, rows = 1:3)
  refused(prior_heterogeneity = normal, prior_heterogeneity_null = NULL, rows = 1:3, f = BMA.mv)
  # without the redundant estimates, or with estimates that are not redundant
  proper(prior_heterogeneity = normal, rows = c(1, 2, 4, 5))
  proper(prior_heterogeneity = normal, y = d$y + c(0, 0, .1, 0, 0, 0))
})

test_that("the normal approximation warns at a limit of the parameter", {
  fit <- suppressWarnings(brma(yi = c(.1, .3, .2, .5), sei = c(.1, .2, .15, .2), cluster = c(1, 1, 2, 2), measure = "GEN",
                               prior_unit_information_sd = 1, sample = 200, burnin = 100, adapt = 100, chains = 1, seed = 1, silent = TRUE))
  printed <- function(null, method) paste(capture.output(print(suppressWarnings(hypothesis(fit, null, density_method = method)))), collapse = " ")
  expect_match(printed("rho = 0", "normal"), "limit of the parameter")
  expect_no_match(printed("rho = .5", "normal"), "limit of the parameter")
  expect_no_match(printed("rho = 0", "KDE"), "limit of the parameter")
})
