test_data <- function() {
  set.seed(11)
  d <- data.frame(study = rep(1:8, each = 3), x = rnorm(24, 5, 2), f = factor(rep(c("a", "b", "c"), 8)),
                  h = factor(rep(c("u", "v"), 12)), vi = .04)
  d$yi <- .2 + rnorm(8, 0, .2)[d$study] + rnorm(24, 0, .25)
  d
}

test_that("cluster predictions of fitted rows are posterior draws of the cluster locations", {
  d <- test_data()
  tau <- .3
  rho <- .6
  fit <- brma(yi = yi, vi = vi, cluster = study, data = d, measure = "SMD", prior_effect = prior("point", list(.1)),
              prior_heterogeneity = prior("point", list(tau)), prior_heterogeneity_allocation = prior("point", list(rho)),
              sample = 8000L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
  draws <- as.matrix(predict(fit, type = "cluster"))
  # The normal posterior of a cluster mean given three estimates
  between <- rho * tau^2
  within <- (1 - rho) * tau^2 + .04
  variance <- 1 / (1 / between + 3 / within)
  mean <- .1 + variance * tapply(d$yi - .1, d$study, sum) / within
  first <- draws[, match(1:8, d$study)]
  expect_lt(max(abs(colMeans(first) - mean)), 5 * sqrt(variance / 8000))
  expect_lt(max(abs(apply(first, 2L, stats::var) / variance - 1)), 5 * sqrt(2 / 8000))
  expect_equal(draws[, 1L], draws[, 2L])
})

test_that("rescale_priors applies to a null prior that is the only prior", {
  d <- test_data()
  scale_of <- function(...) .analysis(BMA(yi = yi, vi = vi, data = d, measure = "SMD", ..., only_priors = TRUE),
                                      allow_prior = TRUE)$priors
  effect <- scale_of(prior_effect = NULL, prior_effect_null = prior("normal", list(0, .2)), rescale_priors = 2)
  expect_equal(effect$mu_intercept$parameters$sd, .4)
  tau <- scale_of(prior_heterogeneity = NULL, prior_heterogeneity_null = prior("normal", list(0, .1), list(0, Inf)),
                  rescale_priors = 2)
  expect_equal(tau$tau$parameters$sd, .2)
})

test_that("a null allocation prior without an alternative is the prior of every model", {
  d <- test_data()
  allocation <- function(...) {
    a <- .analysis(BMA(yi = yi, vi = vi, cluster = study, data = d, measure = "SMD", ..., only_priors = TRUE),
                   allow_prior = TRUE)
    list(a$priors$rho, a$nulls$rho)
  }
  half <- prior("point", list(.5))
  for (off in list(NULL, FALSE)) {
    expect_identical(allocation(prior_heterogeneity_allocation = off, prior_heterogeneity_allocation_null = half),
                     list(half, NULL))
    expect_error(allocation(prior_heterogeneity_allocation = off), "allocation prior or its null", class = "RoBMA_input_error")
  }
  expect_identical(allocation(), list(prior("beta", list(1, 1)), NULL))
  expect_identical(allocation(prior_heterogeneity_allocation_null = half), list(prior("beta", list(1, 1)), half))
})

test_that("priors that depend on the order of the levels are refused in location and scale formulas", {
  d <- test_data()
  centered <- prior_factor("mnormal", list(0, .5), contrast = "meandif")
  treatment <- function(distribution, ...) prior_factor(distribution, list(0, .5), ..., contrast = "treatment")
  priors <- function(law) list(f = centered, h = treatment("normal"), "f:h" = law)
  specify <- function(...) brma(yi = yi, vi = vi, data = d, measure = "SMD", ..., only_priors = TRUE)
  bad <- "BayesTools_basis_dependent_prior"
  expect_error(specify(mods = ~ f * h, prior_mods = priors(treatment("normal", list(0, Inf)))), "f:h", class = bad)
  expect_error(specify(mods = ~ f * h, prior_mods = priors(treatment("cauchy"))), class = bad)
  expect_error(specify(scale = ~ f * h, prior_scale = priors(treatment("normal", list(0, Inf)))), class = bad)
  expect_s3_class(specify(mods = ~ f * h, prior_mods = priors(treatment("normal"))), "only_priors.brma")
})

test_that("one note names the reference levels with a coefficient fixed at zero", {
  d <- test_data()
  specify <- function(..., fun = brma) fun(yi = yi, vi = vi, data = d, measure = "SMD", ..., only_priors = TRUE)
  multivariate <- function(...) brma.mv(yi = yi, V = vi, data = d, measure = "SMD", ..., only_priors = TRUE)
  cases <- function(expr) {
    notes <- list()
    withCallingHandlers(expr, RoBMA_formula_reference_zero = function(note) {
      notes[[length(notes) + 1L]] <<- note$cases
      invokeRestart("muffleMessage")
    })
    expect_lte(length(notes), 1L)
    if (length(notes)) unname(as.list(notes[[1L]][c("block", "term", "reference", "omitted")]))
  }
  expect_identical(cases(specify(mods = ~ f + f:x)), list(NA_character_, "f:x", "a", "x"))
  expect_identical(cases(specify(scale = ~ f + f:x)), list(NA_character_, "f:x", "a", "x"))
  expect_identical(cases(specify(mods = ~ 0 + f)), list(NA_character_, "f", "a", "intercept"))
  expect_identical(cases(multivariate(random = ~ us(1 + f:x | study))), list("study", "f:x", "a", "x"))
  expect_identical(cases(multivariate(random = list(study = ~ 1 | study, h = ~ 1 | h), scale = list(study = ~ f + f:x))),
                   list(NA_character_, "f:x", "a", "x"))
  expect_identical(cases(multivariate(mods = ~ f + f:x, random = list(~ us(0 + f | study), ~ 1 | h)))[2:4],
                   list(c("f:x", "f"), c("a", "a"), c("x", "intercept")))
  expect_null(cases(specify(mods = ~ f * x)))
  expect_null(cases(specify(mods = ~ f + f:x, fun = BMA)))
  expect_null(cases(specify(mods = ~ f + f:x, formula_parsing = "R")))
  expect_null(cases(specify(mods = ~ f + f:x, prior_mods = list("f:x" = NULL))))
})
