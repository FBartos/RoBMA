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

test_that("model-averaged analyses refuse mixture and spike-and-slab priors", {
  d <- test_data()
  normal <- prior("normal", list(0, .5))
  zero <- prior("point", list(0))
  specify <- function(..., fun = BMA) fun(yi = yi, vi = vi, data = d, measure = "SMD", ..., only_priors = TRUE)
  spikes <- list(BayesTools::bt_gate(normal), BayesTools::bt_mixture(list(zero, normal)),
                 BayesTools::bt_mixture(list(normal, prior("normal", list(0, .1)))))
  for (law in spikes) for (fun in list(BMA, RoBMA)) {
    expect_error(specify(prior_effect = law, fun = fun), "'prior_effect_null'", class = "RoBMA_input_error")
    expect_error(specify(prior_heterogeneity = law, fun = fun), "'prior_heterogeneity_null'", class = "RoBMA_input_error")
    expect_error(specify(prior_effect_null = law, fun = fun), "'prior_effect_null'", class = "RoBMA_input_error")
    expect_error(specify(mods = ~ x, prior_mods = list(x = law), fun = fun), "'prior_mods_null'", class = "RoBMA_input_error")
  }
  expect_error(specify(scale = ~ x, prior_scale = list(x = spikes[[1L]])), "'prior_scale_null'", class = "RoBMA_input_error")
  expect_error(BMA.mv(yi = yi, V = vi, data = d, measure = "SMD", random = ~ 1 | study, only_priors = TRUE,
                      prior_heterogeneity = BayesTools::prior_random(sd = BayesTools::bt_gate(prior("normal", list(0, .5), list(0, Inf))))),
               class = "RoBMA_input_error")
  expect_s3_class(specify(prior_effect = list(normal, prior("normal", list(0, .1)))), "only_priors.brma")
})

test_that("brma() treats a spike-and-slab prior as the matching model average", {
  d <- test_data()
  zero <- function(weight) prior("point", list(0), prior_weights = weight)
  normal <- function(weight = 1) prior("normal", list(0, .5), prior_weights = weight)
  half <- prior("normal", list(0, .3), list(0, Inf))
  gate <- BayesTools::bt_gate
  single <- function(..., fun = brma) {
    fun(yi = yi, vi = vi, data = d, measure = "SMD", ..., sample = 1000L, chains = 2L, adapt = 300L, burnin = 300L, seed = 2L,
        silent = TRUE, convergence_checks = NULL)
  }
  average <- function(...) single(..., fun = BMA)
  same <- function(x, y, tables) {
    x <- summary(x)
    y <- summary(y)
    for (table in c(tables, "estimates")) expect_equal(x[[table]], y[[table]], info = table)
    expect_match(x$name, "^Bayesian (Random|Mixed|Location)")
  }

  effect <- single(prior_effect = gate(normal(), .3), prior_heterogeneity = half)
  same(effect, average(prior_effect = normal(.3), prior_effect_null = zero(.7), prior_heterogeneity = half,
                       prior_heterogeneity_null = NULL), "inclusion_components")
  same(single(prior_effect = BayesTools::bt_mixture(list(zero(7), normal(3))), prior_heterogeneity = half), effect,
       "inclusion_components")
  expect_equal(summary(effect)$inclusion_components$prior_prob, .3)
  expect_error(summary(effect, conditional = TRUE), class = "RoBMA_input_error")
  same(single(prior_effect = normal(), prior_heterogeneity = gate(half)),
       average(prior_effect = normal(), prior_effect_null = NULL, prior_heterogeneity = half), "inclusion_components")

  # a factor has one inclusion for all of its coefficients
  factor_law <- prior_factor("mnormal", list(0, .3), contrast = "meandif")
  moderated <- single(mods = ~ x + f, prior_mods = list(x = gate(normal(), .3), f = gate(factor_law)), prior_effect = normal(),
                      prior_heterogeneity = half, set_contrast_factor_predictors = "meandif")
  expect_equal(summary(moderated)$inclusion_mods$prior_prob, c(.3, .5))
  expect_identical(rownames(summary(moderated)$inclusion_mods), c("x", "f"))
  same(single(scale = ~ x, prior_scale = list(x = gate(normal(), .3)), prior_effect = normal(), prior_heterogeneity = half),
       average(scale = ~ x, prior_scale = list(x = normal(.3)), prior_scale_null = list(x = zero(.7)), prior_effect = normal(),
               prior_effect_null = NULL, prior_heterogeneity = half, prior_heterogeneity_null = NULL), "inclusion_scale")

  # the SD of one random effect in a multivariate model
  random_sd <- function(...) {
    brma.mv(yi = yi, V = vi, data = d, measure = "SMD", prior_effect = normal(), sample = 1000L, chains = 2L, adapt = 300L,
            burnin = 300L, seed = 2L, silent = TRUE, convergence_checks = NULL, ...)
  }
  blocks <- BayesTools::prior_random(study = BayesTools::random_block(sd = gate(half, .3)), h = BayesTools::random_block(sd = half))
  multivariate <- summary(random_sd(random = list(study = ~ 1 | study, h = ~ 1 | h), prior_heterogeneity = blocks))
  expect_equal(multivariate$inclusion_random$prior_prob, .3)
  expect_identical(rownames(multivariate$inclusion_random), "study")
  common <- summary(random_sd(random = ~ 1 | study, prior_heterogeneity = BayesTools::prior_random(sd = gate(half, .3))))
  expect_equal(common$inclusion_components$prior_prob, .3)
  plain <- summary(random_sd(random = ~ 1 | study, prior_heterogeneity = BayesTools::prior_random(sd = half)))
  expect_length(plain$inclusion_components, 0L)

  # a mixture without a point at zero stays a plain prior
  plain <- single(prior_effect = BayesTools::bt_mixture(list(normal(), prior("normal", list(0, .1)))), prior_heterogeneity = half)
  expect_length(summary(plain)$inclusion_components, 0L)

  specify <- function(...) brma(yi = yi, vi = vi, data = d, measure = "SMD", ..., only_priors = TRUE)
  expect_error(specify(scale = ~ x, prior_heterogeneity = gate(half)), "positive heterogeneity", class = "RoBMA_input_error")
  expect_error(specify(mods = ~ x + yi, prior_mods = gate(prior_regularized("lasso", scale = .3))), "shared by several terms",
               class = "RoBMA_unavailable")
})

test_that("results of brma() average over the point of a spike-and-slab prior", {
  d <- test_data()
  fit <- brma(yi = yi, vi = vi, data = d, measure = "SMD", prior_effect = BayesTools::bt_gate(prior("normal", list(0, .5)), .3),
              prior_heterogeneity = prior("point", list(0)), sample = 10000L, chains = 2L, adapt = 300L, burnin = 300L, seed = 2L,
              silent = TRUE, convergence_checks = NULL)
  # The normal posterior and the Bayes factor of a common effect
  n <- nrow(d)
  bf <- stats::dnorm(mean(d$yi), 0, sqrt(.04 / n + .25)) / stats::dnorm(mean(d$yi), 0, sqrt(.04 / n))
  included <- .3 * bf / (.3 * bf + .7)
  variance <- 1 / (n / .04 + 4)
  positive <- included * stats::pnorm(0, variance * n / .04 * mean(d$yi), sqrt(variance), lower.tail = FALSE)
  error <- 5 * sqrt(.25 / 5000)
  expect_lt(abs(summary(fit)$inclusion_components$post_prob - included), error)
  for (conditional in c(TRUE, FALSE)) {
    test <- hypothesis(fit, "mu > 0", conditional = conditional, include_probabilities = TRUE)
    expect_equal(test$prior_prob_alt, .15)
    expect_lt(abs(test$posterior_prob_alt - positive), error)
  }
  # the point keeps its mass in the prior of the plot
  spikes <- prepare_plot(fit, "prior", "mu", conditional = TRUE)$payload$spikes
  expect_equal(spikes$mass[spikes$x == 0], .7)
})
