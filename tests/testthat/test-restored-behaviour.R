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

test_that("cluster predictions of a selection model have the uncertainty of the cluster locations", {
  d <- test_data()
  # Equal weights leave the normal posterior of the test above.
  weights <- prior_weightfunction("one-sided", .05, wf_fixed(c(1, 1)), model = selection_model(other_random_effects = "integrate"))
  fit <- bselmodel(yi = yi, vi = vi, cluster = study, data = d, measure = "SMD", prior_effect = prior("point", list(.1)),
                   prior_heterogeneity = prior("point", list(.3)), prior_heterogeneity_allocation = prior("point", list(.6)),
                   prior_bias = weights, sample = 4000L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE,
                   convergence_checks = NULL)
  variance <- 1 / (1 / .054 + 3 / .076)
  mean <- .1 + variance * tapply(d$yi - .1, d$study, sum) / .076
  first <- as.matrix(predict(fit, type = "cluster"))[, match(1:8, d$study)]
  expect_lt(max(abs(colMeans(first) - mean)), 5 * sqrt(variance / 4000))
  expect_lt(max(abs(apply(first, 2L, stats::var) / variance - 1)), 5 * sqrt(2 / 4000))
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

test_that("rescale_priors applies to every prior with a scale", {
  d <- test_data()
  tau <- function(law) {
    a <- .analysis(brma(yi = yi, vi = vi, data = d, measure = "SMD", prior_heterogeneity = law, rescale_priors = 2,
                        only_priors = TRUE), allow_prior = TRUE)
    a$priors$tau
  }
  at <- c(.05, .3, 1.1)
  for (law in list(prior("uniform", list(0, .8)), prior("gamma", list(shape = 2, rate = 5)), prior("lognormal", list(-1, .5)),
                   prior("exponential", list(3)))) {
    expect_equal(BayesTools::bt_cdf(tau(law), 2 * at), BayesTools::bt_cdf(law, at))
  }
  expect_error(tau(prior("beta", list(1, 2))), "rescale_priors", class = "RoBMA_input_error")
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

test_that("the contrasts of a factor decide between univariate and multivariate priors", {
  d <- test_data()
  specify <- function(contrast, ...) brma(yi = yi, vi = vi, data = d, measure = "SMD", set_contrast_factor_predictors = contrast, ..., only_priors = TRUE)
  univariate <- list(prior("normal", list(0, .5)), prior("normal", list(0, .5), list(0, Inf)), prior("t", list(0, .5, 4)), prior("cauchy", list(0, .5)))
  multivariate <- list(prior_factor("mnormal", list(0, .5), contrast = "meandif"), prior_factor("mt", list(0, .5, 4), contrast = "meandif"))
  bad <- "BayesTools_contrast_prior"
  for (term in c("f", "h")) {
    formula <- stats::reformulate(c("x", term))
    for (law in univariate) {
      laws <- stats::setNames(list(law), term)
      # no conversion, also for two levels and for one prior of all terms
      expect_error(specify("meandif", mods = formula, prior_mods = laws), "multivariate prior", class = bad)
      expect_error(specify("meandif", mods = formula, prior_mods = law), "multivariate prior", class = bad)
      expect_error(specify("meandif", scale = formula, prior_scale = laws), "multivariate prior", class = bad)
      expect_s3_class(specify("treatment", mods = formula, prior_mods = laws), "only_priors.brma")
    }
    for (law in multivariate) {
      expect_s3_class(specify("meandif", mods = formula, prior_mods = stats::setNames(list(law), term)), "only_priors.brma")
      expect_s3_class(specify("meandif", mods = formula, prior_mods = law), "only_priors.brma")
    }
  }
  # In one dimension the joint law is the univariate one.
  numeric <- function(law) specify("meandif", mods = ~ x, prior_mods = law)
  expect_identical(numeric(multivariate[[1L]]), numeric(univariate[[1L]]))
  expect_identical(numeric(multivariate[[2L]]), numeric(univariate[[3L]]))
  expect_error(specify("meandif", mods = ~ poly(x, 2) + f, prior_mods = multivariate[[2L]]), "columns of poly", class = "RoBMA_input_error")
  for (law in multivariate) {
    expect_error(specify("meandif", mods = ~ x, prior_mods = list(x = law)), "categorical axis", class = "RoBMA_input_error")
    # the unit of the coefficients stays
    attr(law, "multiply_by") <- 7
    model <- .analysis(specify("meandif", mods = ~ x + f, prior_mods = law), allow_prior = TRUE)$model
    expect_equal(unlist(model$modifiers[c("mu_x", "mu_f[1]", "mu_f[2]")], use.names = FALSE), rep(7, 3))
  }
  # a name that is no term must not become a group of all terms
  wrong <- function(key, law, parsing, ...) {
    priors <- stats::setNames(list(law), key)
    for (argument in c("prior_mods", "prior_mods_null", "prior_scale", "prior_scale_null")) {
      args <- list(yi = quote(yi), vi = quote(vi), data = d, measure = "SMD", mods = ~ x + f + f:x, scale = ~ x + f + f:x, formula_parsing = parsing, only_priors = TRUE)
      args[[argument]] <- priors
      expect_error(do.call(BMA, args), paste0("'", argument, "' is not a term of the formula. Its terms are 'x', 'f', 'x:f'"), fixed = TRUE, class = "RoBMA_input_error")
    }
  }
  for (parsing in c("declared", "R")) {
    for (key in c("mu_f[1]", "mu_f[3]", "mu_x", "mu_x:f", "f[1]", "f:x", "log_tau_f[1]", "log_tau_intercept")) wrong(key, prior_regularized("lasso", 1), parsing)
    wrong("log_tau_intercept", prior("normal", list(0, 7), list(0, Inf)), parsing)
    # also with 'terms', because the name can be the one of another coefficient
    for (key in c("mu_x", "log_tau_intercept", "f:x")) wrong(key, prior_regularized("lasso", 1, terms = "f"), parsing)
    expect_error(specify("treatment", mods = ~ x + x:f, prior_mods = list(f = prior_regularized("lasso", 1, terms = "x:f")), formula_parsing = parsing), "not a term of the formula", class = "RoBMA_input_error")
    expect_length(specify("treatment", mods = ~ x + f, prior_mods = list("A - ._2" = prior_regularized("lasso", 1, terms = "f")), formula_parsing = parsing), length(specify("treatment", mods = ~ x + f)))
    # a term cannot name a group of other terms, which a spike would hide
    for (law in list(prior_regularized("lasso", 1, terms = "f"), prior_regularized("lasso", 1, terms = c("x", "f", "x:f")), BayesTools::bt_gate(prior_regularized("lasso", 1, terms = "f"), 0))) for (key in c("x", "x:f")) {
      expect_error(specify("treatment", mods = ~ x * f, prior_mods = stats::setNames(list(law), key), formula_parsing = parsing), "cannot be the name of a shrinkage group", class = "RoBMA_input_error")
      expect_error(specify("treatment", mods = ~ x, scale = ~ x * f, prior_scale = stats::setNames(list(law), key), formula_parsing = parsing), "cannot be the name of a shrinkage group", class = "RoBMA_input_error")
    }
    expect_error(specify("treatment", mods = ~ x + x:f, prior_mods = list(f = prior_regularized("lasso", 1)), formula_parsing = parsing), "not a term of the formula", class = "RoBMA_input_error")
    expect_error(BMA(yi = yi, vi = vi, data = d, measure = "SMD", mods = ~ 0 + x + f, prior_mods_null = list(intercept = prior_regularized("lasso", 1)), formula_parsing = parsing, only_priors = TRUE), "not a term of the formula", class = "RoBMA_input_error")
  }
})

test_that("one factor prior of all terms sets the contrasts of a factor without a main effect", {
  d <- test_data()
  laws <- c(lapply(c("meandif", "orthonormal"), function(contrast) prior_factor("mt", list(0, .5, 4), contrast = contrast)),
            list(prior_factor("mcauchy", list(0, .5)), prior_regularized("lasso", 1, contrast = "meandif")))
  for (law in laws) {
    fit <- brma(yi = yi, vi = vi, data = d, measure = "SMD", mods = ~ x + x:f, prior_mods = law, only_priors = TRUE)
    expect_identical(.analysis(fit, allow_prior = TRUE)$design$term_contrast[["x:f"]], c(f = law$contrast))
  }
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
  # the base rate has neither a spike nor a null prior
  counts <- data.frame(x1 = c(2, 3), x2 = c(4, 1), n1 = c(20, 30), n2 = c(20, 30))
  for (law in list(BayesTools::bt_gate(prior("beta", list(1, 1))), BayesTools::bt_mixture(list(prior("beta", list(1, 1)), prior("beta", list(2, 2)))))) {
    for (fun in list(BMA.glmm, brma.glmm)) {
      expect_error(fun(ai = x1, ci = x2, n1i = n1, n2i = n2, data = counts, measure = "OR", prior_baserate = law, only_priors = TRUE),
                   "scalar baseline", class = "RoBMA_input_error")
    }
  }
  expect_error(specify(scale = ~ x, prior_scale = list(x = spikes[[1L]])), "'prior_scale_null'", class = "RoBMA_input_error")
  expect_error(BMA.mv(yi = yi, V = vi, data = d, measure = "SMD", random = ~ 1 | study, only_priors = TRUE,
                      prior_heterogeneity = BayesTools::prior_random(sd = BayesTools::bt_gate(prior("normal", list(0, .5), list(0, Inf))))),
               class = "RoBMA_input_error")
  expect_s3_class(specify(prior_effect = list(normal, prior("normal", list(0, .1)))), "only_priors.brma")
  correlation <- BayesTools::prior_random(study = BayesTools::random_block(sd = prior("normal", list(0, .5), list(0, Inf)),
    cor = BayesTools::bt_mixture(list(prior("point", list(.1)), prior("point", list(.3))))))
  for (fun in list(BMA.mv, RoBMA.mv)) {
    expect_error(fun(yi = yi, V = vi, data = d, measure = "SMD", random = ~ 1 + x | study, only_priors = TRUE,
                     prior_heterogeneity = correlation), "prior_random()", fixed = TRUE, class = "RoBMA_input_error")
    # alternatives are a list also in multivariate models
    half <- function(sd, weight) prior("normal", list(0, sd), list(0, Inf), prior_weights = weight)
    spec <- .analysis(fun(yi = yi, V = vi, data = d, measure = "SMD", random = ~ 1 | study, only_priors = TRUE,
                          prior_heterogeneity = list(half(.5, 2), half(.1, 3))), allow_prior = TRUE)
    expect_equal(spec$priors$tau$probability, c(.4, .6))
  }
})

test_that("every component of a heterogeneity mixture is truncated at zero", {
  d <- test_data()
  mixture <- BayesTools::bt_mixture(list(prior("normal", list(0, .5)), prior("normal", list(0, .1), prior_weights = 3)))
  spiked <- BayesTools::bt_mixture(c(mixture$laws, list(prior("point", list(0)))))
  priors <- function(...) .analysis(brma(yi = yi, vi = vi, data = d, measure = "SMD", ..., only_priors = TRUE), allow_prior = TRUE)$priors
  for (law in list(mixture, spiked)) {
    expect_warning(result <- priors(prior_heterogeneity = law)$tau, "truncated at zero")
    expect_identical(vapply(result$laws, `[[`, 0, "lower"), c(0, 0))
    expect_equal(result$probability, c(.25, .75))
  }
  expect_warning(result <- priors(scale = ~ x, prior_scale = list(intercept = mixture))$tau, "truncated to positive")
  expect_identical(vapply(result$laws, `[[`, 0, "lower"), c(0, 0))
  expect_warning(fit <- brma(yi = yi, vi = vi, data = d, measure = "SMD", prior_effect = prior("point", list(.2)),
    prior_heterogeneity = mixture, sample = 500L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE,
    convergence_checks = NULL), "truncated at zero")
  expect_gte(min(.analysis(fit)$draws[, "tau"]), 0)
})

test_that("a spike belongs to the terms of its prior", {
  d <- transform(test_data(), z = rep(c(-1, -1, 1, 1), 6), mu_x = rep(c(-1, 1), 12))
  gate <- function(law) BayesTools::bt_gate(law, .25)
  ridge <- function(...) prior_regularized("ridge", .25, ...)
  inclusion <- function(mods, prior, ...) {
    .analysis(brma(yi = yi, vi = vi, data = d, measure = "SMD", mods = mods, prior_mods = prior, ..., only_priors = TRUE),
              allow_prior = TRUE)$model$inclusion
  }
  expect_equal(unlist(inclusion(~ x + z, gate(ridge(terms = "x")))[c("x", "z")]), c(x = .25, z = 1))
  expect_equal(unlist(inclusion(~ x + z, list(group = gate(ridge(terms = "x"))))[c("x", "z")]), c(x = .25, z = 1))
  expect_equal(unlist(inclusion(~ x + z, list(x = prior("normal", list(0, 1)), rest = gate(ridge())))[c("x", "z")]), c(x = 1, z = .25))
  expect_equal(unlist(inclusion(~ x + z, gate(prior("normal", list(0, 1))))[c("x", "z")]), c(x = .25, z = .25))
  factor_law <- prior_factor("mt", list(0, .3, 4), contrast = "meandif")
  expect_equal(unlist(inclusion(~ x + f, list(x = prior("normal", list(0, 1)), f = gate(factor_law)))[c("x", "f")]), c(x = 1, f = .25))
  # an excluded prior belongs to the same terms, whatever names them
  for (p in c(0, .25, 1)) {
    single <- function(...) BayesTools::bt_gate(ridge(...), p)
    for (prior in list(single(terms = "x"), list(pool = single(terms = "x")), list(z = prior("normal", list(0, 1)), pool = single()))) {
      stated <- inclusion(~ x + z, prior)
      expect_equal(unlist(stated[c("x", "z")]), c(x = if (p == 0) 1 else p, z = 1), info = p)
    }
  }
  # a term whose name is also a coefficient of another term
  spike <- gate(prior("normal", list(0, .25)))
  wide <- prior("normal", list(0, .35))
  for (prior in list(list(x = spike, mu_x = wide), list(mu_x = wide, x = spike))) {
    expect_equal(unlist(inclusion(~ x + mu_x, prior)[c("x", "mu_x")]), c(x = .25, mu_x = 1))
  }
  expect_error(inclusion(~ x + z, gate(ridge())), "shared by several terms", class = "RoBMA_unavailable")

  # a mixture inside of a stated gate keeps its own point
  nested <- BayesTools::bt_gate(BayesTools::bt_mixture(list(prior("point", list(0)), prior("point", list(.1)))), .4)
  expect_equal(inclusion(~ x, list(x = nested))[["x"]], .4)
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
    # a model average also lists the components that all of its models include
    optional <- function(table) BayesTools::bt_table_subset(table, table$prior_prob < 1)
    for (table in tables) expect_equal(as.data.frame(optional(x[[table]])), as.data.frame(optional(y[[table]])), info = table)
    expect_equal(x$estimates, y$estimates)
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
  expect_equal(multivariate$inclusion_components$prior_prob, .3)
  expect_identical(rownames(multivariate$inclusion_components), "Heterogeneity: study")
  common <- summary(random_sd(random = ~ 1 | study, prior_heterogeneity = BayesTools::prior_random(sd = gate(half, .3))))
  expect_equal(common$inclusion_components$prior_prob, .3)
  expect_error(random_sd(random = ~ x | study, prior_heterogeneity = BayesTools::prior_random(sd = gate(half, .3))),
               "several SDs", class = "RoBMA_unavailable")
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
  # Bayes factors of marginal means average over the point as well
  means <- marginal_means(fit, parameter = "intercept", bf = TRUE, hypothesis_control = list(hypothesis = ". = 0.1"))
  prior_density <- .3 * stats::dnorm(.1, 0, .5)
  posterior_density <- included * stats::dnorm(.1, variance * n / .04 * mean(d$yi), sqrt(variance))
  expect_equal(as.data.frame(summary(means))$BF10, prior_density / posterior_density, tolerance = .05)
  # every form of a statement has the same prior and posterior
  interval <- hypothesis(fit, "0 < mu < 0.2", include_probabilities = TRUE)
  logical <- hypothesis(fit, "mu > 0 & mu < 0.2", include_probabilities = TRUE)
  expect_equal(interval$prior_prob_alt, .3 * (stats::pnorm(.4) - .5))
  expect_equal(logical$prior_prob_alt, interval$prior_prob_alt)
  expect_equal(logical$BF, interval$BF)
  # marginal means ask for no conditional density in a plot either
  conditional <- marginal_means(fit, parameter = "intercept", type = "conditional", bf = FALSE)
  expect_equal(as.data.frame(summary(conditional))$Mean, as.data.frame(summary(means))$Mean)
  expect_no_error(prepare_plot(conditional, "marginal_means", "intercept"))
  # the point keeps its mass in the prior of the plot
  spikes <- prepare_plot(fit, "prior", "mu", conditional = TRUE)$payload$spikes
  expect_equal(spikes$mass[spikes$x == 0], .7)
})

test_that("a spike is refused next to an allocation with inclusions", {
  d <- transform(test_data(), row = seq_len(24))
  specify <- function(sd, ...) {
    allocation <- BayesTools::random_variance_allocation(name = "split", terms = c("study", "row"), sd = sd,
                                                         inclusion = list(study = prior("point", list(.5))))
    brma.mv(yi = yi, V = vi, data = d, measure = "SMD", random = list(study = ~ 1 | study, row = ~ 1 | row),
            prior_heterogeneity = BayesTools::prior_random(allocation = allocation), ..., only_priors = TRUE)
  }
  message <- "inclusion probabilities is not supported"
  expect_error(specify(prior("point", list(.2)), prior_effect = BayesTools::bt_gate(prior("normal", list(0, .5)), .3)), message,
               class = "RoBMA_unavailable")
  expect_no_error(specify(prior("point", list(.2)), prior_effect = prior("normal", list(0, .5))))
})

test_that("a cluster allocation accepts a spike-and-slab prior", {
  d <- test_data()
  point <- function(x, weight = 1) prior("point", list(x), prior_weights = weight)
  for (law in list(BayesTools::bt_gate(point(.5), .3), BayesTools::bt_mixture(list(point(0, 7), point(.5, 3))))) {
    fit <- brma(yi = yi, vi = vi, cluster = study, data = d, measure = "SMD", prior_effect = point(0), prior_heterogeneity = point(.3),
                prior_heterogeneity_allocation = law, sample = 500L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L,
                silent = TRUE, convergence_checks = NULL)
    expect_equal(summary(fit)$inclusion_components$prior_prob, .3)
  }
})

test_that("the indicator of a factor with a mixture prior records its inclusion", {
  d <- test_data()
  point <- function(x) prior("point", list(x))
  d$two <- factor(rep(c("a", "b"), 12))
  law <- BayesTools::bt_gate(BayesTools::bt_mixture(list(point(-.2), point(.2))), .5)
  for (term in c("f", "two")) {
    fit <- brma(yi = yi, vi = vi, data = d, measure = "SMD", mods = stats::reformulate(term), prior_mods = setNames(list(law), term),
                prior_effect = point(0), prior_heterogeneity = point(.2), sample = 500L, chains = 1L, adapt = 100L, burnin = 100L,
                seed = 2L, silent = TRUE, convergence_checks = NULL)
    draws <- as.matrix(as_draws_matrix(fit))
    indicator <- draws[, grep("_indicator", colnames(draws))]
    expect_equal(indicator == 2, .analysis(fit)$draws[, .analysis(fit)$design$ids[2L]] != 0, ignore_attr = TRUE, info = term)
    expect_true(all(indicator %in% 1:2), info = term)
  }
})

test_that("hypothesis() accepts the name of a random standard deviation in the summary", {
  d <- transform(test_data(), row = seq_len(24))
  half <- prior("normal", list(0, .2), list(0, Inf))
  fit <- brma.mv(yi = yi, V = vi, data = d, measure = "SMD", random = list(study = ~ 1 | study, row = ~ 1 | row),
                 prior_effect = prior("point", list(0)), prior_heterogeneity = BayesTools::prior_random(sd = half),
                 sample = 500L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
  expect_equal(hypothesis(fit, "tau(study) > 0.1")$BF, hypothesis(fit, "study: tau > 0.1")$BF)
  expect_equal(hypothesis(fit, "tau(study) > 0.1", component = "random")$BF, hypothesis(fit, "tau(study) > 0.1")$BF)
  # an SD that changes with a predictor is the one at the mean of the predictor, as in summary_heterogeneity()
  varying <- brma.mv(yi = yi, V = vi, data = d, measure = "SMD", random = list(study = ~ 1 | study, row = ~ 1 | row),
                     scale = list(study = ~ x), prior_effect = prior("point", list(0)), prior_heterogeneity = half,
                     sample = 500L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
  intercept <- as.data.frame(summary_heterogeneity(varying)[["study"]])$Mean
  test <- function(name, bound) hypothesis(varying, paste(name, ">", bound), include_probabilities = TRUE)
  for (name in c("tau(study)", "study: tau")) expect_equal(test(name, .1)$BF, test("tau_study", .1)$BF, info = name)
  for (name in c("tau2(study)", "study: tau2")) expect_equal(test(name, .01)$BF, test("tau_study", .1)$BF, info = name)
  values <- function(name) as.numeric(.plot_values(varying, .analysis(varying), .plot_selector(.analysis(varying), name))$values)
  expect_equal(c(mean(values("tau(study)")), mean(values("tau2(study)"))), intercept[1:2])
  # posterior draws and plots hold every value of the table
  draws <- colMeans(as.matrix(as_draws_matrix(varying, include_auxiliary = TRUE)))
  for (table in c("study+row", "study", "row")) {
    rows <- as.data.frame(summary_heterogeneity(varying)[[table]])
    labels <- if (table == "study+row") c("tau_total", "tau2_total", "tau2_prop(study)", "tau2_prop(row)") else paste0(c("tau", "tau2"), "(", table, ")")
    expect_equal(unname(draws[labels]), rows$Mean, info = table)
    for (j in seq_along(labels)) expect_equal(mean(values(labels[j])), rows$Mean[j], info = labels[j])
  }
  # both names select it in plots as well
  panel <- function(name, kind = "posterior") prepare_plot(varying, kind, name)$payload
  expect_equal(panel("study: tau"), panel("tau(study)"))
  expect_equal(panel("study: tau")$curves, panel("tau_study")$curves)
  for (name in c("tau(study)", "study: tau")) expect_equal(panel(name, "prior")$curves, panel("tau_study", "prior")$curves)
  expect_equal(subset(hypothesis_quantities(varying), alias == "tau_study")$direction_test, TRUE)
  # the names that summary() gives to unnamed random effects
  unnamed <- function(...) brma.mv(yi = yi, V = vi, data = d, measure = "SMD", random = list(~ 1 | study, ~ 1 | row),
                                   prior_effect = prior("point", list(0)), prior_heterogeneity = half, ..., sample = 500L, chains = 1L,
                                   adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
  constant <- unnamed(scale = list("component 1" = ~ 1, "component 2" = ~ 1))
  for (pair in list(c("tau(component 1) > 0.1", "tau(study) > 0.1"), c("component 1: tau > 0.1", "tau(study) > 0.1"),
                    c("tau2(component 1) > 0.01", "tau2(study) > 0.01"))) {
    expect_equal(hypothesis(constant, pair[1L])$BF, hypothesis(constant, pair[2L])$BF, info = pair[1L])
  }
  changing <- unnamed(scale = list("component 1" = ~ x))
  expect_equal(hypothesis(changing, "component 1: tau > 0.1")$BF, hypothesis(changing, "tau(component 1) > 0.1")$BF)
  selected <- function(name) prepare_plot(changing, "posterior", name)$payload
  expect_equal(selected("component 1: tau"), selected("tau(component 1)"))
  expect_no_error(prepare_plot(changing, "prior", "component 1: tau"))
  # an only random effect, with and without a random slope
  for (random in list(~ 1 | study, ~ us(1 + x | study))) for (scale in list(~ 1, ~ x)) {
    only <- brma.mv(yi = yi, V = vi, data = d, measure = "SMD", random = random, scale = list(study = scale),
                    prior_effect = prior("point", list(0)), prior_scale = list(study = list(intercept = half)),
                    sample = 500L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
    quantities <- .random_quantities(.analysis(only))
    column <- intersect(c("tau_common", "tau"), colnames(quantities))[1L]
    draws <- if (length(all.vars(scale))) .analysis(only)$draws[, "tau_study"] else quantities[, column]
    for (name in c("tau(study)", "study: tau")) {
      expect_equal(as.numeric(.plot_values(only, .analysis(only), .plot_selector(.analysis(only), name))$values),
                   unname(draws), info = name)
      expect_no_error(prepare_plot(only, "posterior", name))
      statement <- paste(name, "> 0.1")
      region <- hypothesis(only, statement, include_probabilities = TRUE)
      if (!length(all.vars(scale))) expect_equal(region$prior_prob_alt, 2 * stats::pnorm(.1, 0, .2, lower.tail = FALSE), info = name)
      expect_equal(region$posterior_prob_alt, mean(draws > .1), info = name)
    }
  }
  # a random slope next to the intercept
  for (random in list(~ us(1 + x | study), ~ diag(1 + x | study))) {
    slopes <- brma.mv(yi = yi, V = vi, data = d, measure = "SMD", random = list(study = random, row = ~ 1 | row),
                      scale = list(study = ~ 1, row = ~ 1), prior_effect = prior("point", list(0)), prior_heterogeneity = half,
                      sample = 500L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
    region <- hypothesis(slopes, "tau(study) > 0.15", include_probabilities = TRUE)
    expect_equal(region$prior_prob_alt, 2 * stats::pnorm(.15, 0, .2, lower.tail = FALSE))
    expect_equal(region$posterior_prob_alt, mean(as.matrix(as_draws_matrix(slopes))[, "tau(study)"] > .15))
    expect_equal(hypothesis(slopes, "study: tau > 0.15", include_probabilities = TRUE)$BF, region$BF)
  }
})

test_that("a spike declared for one random effect does not depend on the common prior", {
  d <- transform(test_data(), row = seq_len(24))
  point <- function(x, weight = 1) prior("point", list(x), prior_weights = weight)
  law <- BayesTools::bt_mixture(list(point(0, 7), point(.2, 3)))
  specify <- function(...) .analysis(brma.mv(
    yi = yi, V = vi, data = d, measure = "SMD", random = list(study = ~ 1 | study, row = ~ 1 | row), prior_effect = point(0), ...,
    only_priors = TRUE), allow_prior = TRUE)
  both <- list(scale = list(study = ~ 1, row = ~ 1),
               prior_scale = list(study = list(intercept = law), row = list(intercept = point(.1))))
  one <- list(scale = list(study = ~ 1), prior_scale = list(study = list(intercept = law)))
  for (args in list(both, c(both, list(prior_heterogeneity = NULL)), c(both, list(prior_heterogeneity = FALSE)),
                    c(one, list(prior_heterogeneity = NULL)), c(one, list(prior_heterogeneity = point(.1))))) {
    a <- do.call(specify, args)
    expect_equal(a$model$inclusion[["tau_study"]], .3)
    expect_equal(a$priors$tau_study$lower, .2)
  }
})

test_that("both ways to state the SD intercept of a scale regression accept the same spike", {
  d <- test_data()
  point <- function(x, weight = 1) prior("point", list(x), prior_weights = weight)
  slope <- list(x = point(.25))
  for (law in list(BayesTools::bt_gate(point(.2), .3), BayesTools::bt_mixture(list(point(0, 7), point(.2, 3))))) {
    specify <- function(...) .analysis(brma.mv(yi = yi, V = vi, data = d, measure = "SMD", random = ~ 1 | study, scale = ~ x,
                                               prior_effect = point(0), ..., only_priors = TRUE), allow_prior = TRUE)
    named <- specify(prior_scale = c(list(intercept = law), slope))
    common <- specify(prior_scale = slope, prior_heterogeneity = law)
    expect_equal(named$model$inclusion[["tau"]], .3)
    expect_equal(named$model$inclusion, common$model$inclusion)
    expect_equal(named$priors$tau$lower, common$priors$tau$lower)
    expect_error(brma(yi = yi, vi = vi, data = d, measure = "SMD", scale = ~ x, prior_scale = c(list(intercept = law), slope)),
                 "positive heterogeneity intercept", class = "RoBMA_input_error")
  }
})

test_that("tests of a cluster SD include every point of the allocation prior", {
  d <- test_data()
  point <- function(x, weight = 1) prior("point", list(x), prior_weights = weight)
  half <- prior("normal", list(0, .3), list(0, Inf))
  # P(tau sqrt(rho) > 0.1) and the prior density at 0.1 for a half-normal tau
  above <- function(rho) if (rho == 0) 0 else 2 * stats::pnorm(.1 / sqrt(rho), 0, .3, lower.tail = FALSE)
  density <- function(rho) if (rho == 0) 0 else 2 * stats::dnorm(.1 / sqrt(rho), 0, .3) / sqrt(rho)
  laws <- list(list(rho = c(0, .25, .75), p = c(.5, .2, .3)), list(rho = c(.25, .75), p = c(.4, .6)))
  for (law in laws) {
    fit <- brma(yi = yi, vi = vi, cluster = study, data = d, measure = "SMD", prior_effect = point(0), prior_heterogeneity = half,
                prior_heterogeneity_allocation = BayesTools::bt_mixture(Map(point, law$rho, law$p)), sample = 2000L, chains = 1L,
                adapt = 300L, burnin = 300L, seed = 2L, silent = TRUE, convergence_checks = NULL)
    region <- hypothesis(fit, "tau(between) > 0.1", include_probabilities = TRUE)
    draws <- .analysis(fit)$draws
    expect_equal(region$prior_prob_alt, sum(law$p * vapply(law$rho, above, 0)))
    expect_equal(region$posterior_prob_alt, mean(draws[, "tau"] * sqrt(draws[, "rho"]) > .1))
    ordinate <- hypothesis(fit, "tau(between) = 0.1", include_densities = TRUE, density_method = "KDE")
    expect_equal(ordinate$prior_density, sum(law$p * vapply(law$rho, density, 0)))
  }
})

test_that("plots and the list of testable quantities include every point of the allocation prior", {
  d <- test_data()
  point <- function(x, weight = 1) prior("point", list(x), prior_weights = weight)
  rho <- c(0, .25, .75)
  p <- c(.5, .2, .3)
  fit <- brma(yi = yi, vi = vi, cluster = study, data = d, measure = "SMD", prior_effect = point(0), prior_heterogeneity = point(.3),
              prior_heterogeneity_allocation = BayesTools::bt_mixture(Map(point, rho, p)), sample = 500L, chains = 1L,
              adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
  sampled <- vapply(rho, function(x) mean(.analysis(fit)$draws[, "rho"] == x), 0)
  for (side in c("within", "between")) {
    sd <- .3 * sqrt(if (side == "within") 1 - rho else rho)
    name <- paste0("tau(", side, ")")
    for (kind in c("prior", "posterior")) {
      panel <- prepare_plot(fit, kind, name)$payload
      at <- order(panel$spikes$x)
      expect_equal(panel$spikes$x[at], sort(sd), info = name)
      expect_equal(panel$spikes$mass[at], (if (kind == "prior") p else sampled)[order(sd)], info = name)
      expect_null(panel$curves, info = name)
    }
    listed <- subset(hypothesis_quantities(fit), alias == name)
    expect_true(listed$direction_test, info = name)
    expect_false(listed$point_test, info = name)
  }
  expect_true(subset(hypothesis_quantities(fit), alias == "rho")$direction_test)
  expect_false(subset(hypothesis_quantities(fit), alias == "mu")$direction_test)
  expect_equal(hypothesis(fit, "tau(between) > 0.1", include_probabilities = TRUE)$prior_prob_alt, .5)
})

test_that("a mixture prior of a moderator that supplies the random-effects SD keeps its components", {
  d <- transform(test_data(), row = seq_len(24))
  half <- function(sd, weight) prior("normal", list(0, sd), list(0, Inf), prior_weights = weight)
  source <- BayesTools::random_variance_allocation("root", terms = c("study", "row"),
                                                   sd_source = BayesTools::random_sd_source("mu_x", positive = TRUE))
  fit <- brma.mv(yi = yi, V = vi, data = d, measure = "SMD", mods = ~ x, random = list(study = ~ 1 | study, row = ~ 1 | row),
                 prior_effect = prior("point", list(0)), prior_mods = list(x = BayesTools::bt_mixture(list(half(.1, 6), half(.3, 4)))),
                 prior_heterogeneity = BayesTools::prior_random(source), standardize_continuous_predictors = FALSE,
                 sample = 500L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
  at <- round(stats::median(.analysis(fit)$draws[, "mu_x"]), 3)
  region <- lapply(paste(c("x", "tau_total"), ">", at), function(x) hypothesis(fit, x, include_probabilities = TRUE))
  expect_equal(region[[2L]]$prior_prob_alt, .6 * 2 * stats::pnorm(-at / .1) + .4 * 2 * stats::pnorm(-at / .3))
  expect_equal(region[[2L]]$BF, region[[1L]]$BF)
  expect_no_error(prepare_plot(fit, "posterior", "tau(study)"))
  # the same source for an only random effect
  only <- function(law, ...) brma.mv(
    yi = yi, V = rep(1, 24), data = d, measure = "SMD", mods = ~ x, random = ~ 1 | study, prior_effect = prior("point", list(0)),
    prior_mods = list(x = law), standardize_continuous_predictors = FALSE, ...,
    prior_heterogeneity = BayesTools::prior_random(study = BayesTools::random_block(
      sd_source = BayesTools::random_sd_source("mu_x", positive = TRUE))))
  point <- function(x, weight) prior("point", list(x), prior_weights = weight)
  fit <- only(BayesTools::bt_mixture(list(point(.1, 6), point(.2, 4))), sample = 500L, chains = 1L, adapt = 100L, burnin = 100L,
              seed = 2L, silent = TRUE, convergence_checks = NULL)
  for (statement in c("tau(study) > 0.15", "tau2 > 0.0225", "x > 0.15")) {
    region <- hypothesis(fit, statement, include_probabilities = TRUE)
    expect_equal(region$prior_prob_alt, .4, info = statement)
    expect_equal(region$posterior_prob_alt, mean(.analysis(fit)$draws[, "mu_x"] > .15), info = statement)
  }
  # and for an only block with a random slope
  slopes <- brma.mv(yi = yi, V = vi, data = d, measure = "SMD", mods = ~ x, random = ~ us(1 + x | study), prior_effect = prior("point", list(0)),
                    prior_mods = list(x = BayesTools::bt_mixture(list(half(.1, 6), half(.3, 4)))), standardize_continuous_predictors = FALSE,
                    prior_heterogeneity = BayesTools::prior_random(study = BayesTools::random_block(
                      sd_source = BayesTools::random_sd_source("mu_x", positive = TRUE))),
                    sample = 500L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
  for (parameter in c("tau(study)", "study: tau", "tau2(study)", "study: tau2")) {
    expect_no_error(prepare_plot(slopes, "posterior", parameter))
  }
  # a moderator that can be excluded cannot supply the SD
  for (law in list(BayesTools::bt_mixture(list(point(0, 6), point(.2, 4))), BayesTools::bt_gate(point(.2, 1), .4))) {
    expect_error(only(law, only_priors = TRUE), "supplies the SD", class = "RoBMA_unavailable")
  }
})

test_that("the Dirichlet option applies to every default weight function", {
  old <- RoBMA.options()
  on.exit(do.call(RoBMA.options, old), add = TRUE)
  RoBMA.options(default_bias_weightfunction.alpha = .75)
  concentrations <- lapply(.psma(1, "PSMA")[1:6], function(branch) branch$weights$alpha)
  expect_identical(concentrations, lapply(c(2, 3, 2, 3, 3, 4), rep, x = .75))
})

test_that("random-effect SDs keep their names and points with mixture priors", {
  set.seed(5)
  d <- data.frame(study = rep(seq_len(12), each = 2), x = rep(c(-1, 1), 12), yi = rnorm(24, 0, .3), vi = .04)
  half <- function(weight = 1) prior("normal", list(0, .2), list(0, Inf), prior_weights = weight)
  point <- function(x, weight) prior("point", list(x), prior_weights = weight)
  fit <- function(...) brma.mv(yi = yi, V = vi, data = d, measure = "SMD", prior_effect = prior("point", list(0)), ...,
                               standardize_continuous_predictors = FALSE, sample = 1000L, chains = 1L, adapt = 200L, burnin = 200L,
                               seed = 4L, silent = TRUE, convergence_checks = NULL)
  shown <- function(object, name) prepare_plot(object, "posterior", name)$payload$spikes
  # a random effect with the name of its slope
  same <- fit(random = list(x = ~ us(1 + x | study)), scale = list(x = ~ 1), prior_scale = list(x = list(intercept = half())))
  draws <- .random_quantities(.analysis(same))
  selected <- function(name) as.numeric(.plot_values(same, .analysis(same), .plot_selector(.analysis(same), name))$values)
  for (name in c("tau(x)", "x: tau(x)")) {
    expect_equal(selected(name), unname(draws[, "tau(x)"]), info = name)
    expect_error(hypothesis(same, paste(name, "> 0.1")), "coefficients of a random effect", class = "RoBMA_density_method_unavailable")
  }
  expect_equal(selected("x: tau"), unname(draws[, "tau_common"]))
  expect_equal(hypothesis(same, "x: tau > 0.1", include_probabilities = TRUE)$posterior_prob_alt, mean(draws[, "tau_common"] > .1))
  expect_error(prepare_plot(same, "prior", "tau(x)"), "coefficients of a random effect", class = "RoBMA_density_method_unavailable")
  expect_no_error(prepare_plot(same, "posterior", "x: tau", prior = TRUE))
  # every plot of an only random effect
  only <- fit(random = ~ us(1 + x | study), prior_heterogeneity = half())
  draws <- .random_quantities(.analysis(only))
  for (name in c("tau2(study)", "study: tau2")) {
    expect_equal(prepare_plot(only, "diagnostic", name)$payload$values$y, unname(draws[, "tau2_common"]), info = name)
    expect_no_error(prepare_plot(only, "posterior", name, prior = TRUE))
  }
  for (name in c("tau(study)", "study: tau")) {
    expect_equal(prepare_plot(only, "diagnostic", name)$payload$values$y, unname(draws[, "tau_common"]), info = name)
    expect_no_error(prepare_plot(only, "posterior", name, prior = TRUE))
    expect_equal(hypothesis(only, paste(name, "> 0.1"), include_probabilities = TRUE)$posterior_prob_alt,
                 mean(draws[, "tau_common"] > .1), info = name)
  }
  priors <- lapply(c("tau_common", "study: tau_common", "study: tau"), function(name) prepare_plot(only, "prior", name)$payload$curves)
  expect_equal(priors[[2L]]$y, priors[[1L]]$y)
  expect_equal(priors[[3L]]$y, priors[[1L]]$y)
  expect_no_error(prepare_plot(only, "prior", "study: tau2_common"))
  own <- fit(random = ~ 1 | study, scale = list(study = ~ 1), prior_scale = list(study = list(intercept = half())))
  for (type in c("trace", "density", "autocorrelation")) expect_no_error(prepare_plot(own, "diagnostic", "study: tau", type = type))
  expect_no_error(prepare_plot(own, "posterior", "tau2(study)", prior = TRUE))
  # separate SDs: their root mean square is a point only if both are
  axes <- fit(random = ~ us(1 + x | study),
              prior_heterogeneity = BayesTools::prior_random(sd = BayesTools::bt_mixture(list(point(.1, 6), half(4)))))
  a <- .analysis(axes)
  states <- vapply(a$mv$structure$axis_ids, function(id) !is.na(.point_state(a, id)), logical(nrow(a$draws)))
  both <- shown(axes, "tau(study)")
  expect_equal(both$x, .1)
  expect_equal(both$mass, mean(rowSums(states) == 2L))
  expect_equal(shown(axes, "tau(x)")$mass, mean(states[, 2L]))
  expect_equal(shown(axes, "tau2(x)")$x, .01)
  expect_equal(prepare_plot(axes, "prior", "tau(x)")$payload$spikes$mass, .6)
  expect_error(hypothesis(axes, "tau(x) = 0.1"), class = "BayesTools_point_mass_at_null")
  expect_true(is.finite(hypothesis(axes, "tau(x) = 0.15", density_method = "KDE")$BF))
})

test_that("a variance test at a point of the prior agrees with the test of the SD", {
  set.seed(6)
  d <- data.frame(study = rep(seq_len(12), each = 2), yi = rnorm(24, 0, .3), vi = .04)
  law <- BayesTools::bt_mixture(list(prior("point", list(.1), prior_weights = 6),
                                     prior("normal", list(0, .2), list(0, Inf), prior_weights = 4)))
  fit <- brma.mv(yi = yi, V = vi, data = d, measure = "SMD", random = ~ 1 | study, prior_effect = prior("point", list(0)),
                 prior_heterogeneity = law, sample = 1000L, chains = 1L, adapt = 200L, burnin = 200L, seed = 4L, silent = TRUE,
                 convergence_checks = NULL)
  region <- function(statement) hypothesis(fit, statement, include_probabilities = TRUE)
  for (sign in c(">", ">=", "<", "<=")) {
    sd <- region(paste("tau", sign, "0.1"))
    variance <- region(paste("tau2", sign, "0.01"))
    expect_equal(variance$prior_prob_alt, sd$prior_prob_alt, info = sign)
    expect_equal(variance$posterior_prob_alt, sd$posterior_prob_alt, info = sign)
  }
  expect_equal(region("tau2 > 0.01")$prior_prob_alt, .8 * stats::pnorm(-.5))
  expect_equal(region("(tau2 > 0.01) & (tau2 < 1)")$posterior_prob_alt, region("(tau > 0.1) & (tau < 1)")$posterior_prob_alt)
  expect_error(hypothesis(fit, "tau2 = 0.01"), class = "BayesTools_point_mass_at_null")
})

test_that("hypothesis_quantities() counts the null values of nuisance slopes", {
  set.seed(7)
  d <- data.frame(yi = rnorm(12, 0, .3), sei = .2, x = rep(c(1, 3), 6))
  fit <- BMA(yi = yi, sei = sei, data = d, measure = "SMD", scale = ~ x, prior_effect = prior("point", list(0)),
             prior_effect_null = NULL, prior_heterogeneity = prior("point", list(.2)), prior_heterogeneity_null = NULL,
             prior_scale = list(x = prior("point", list(.25), prior_weights = 4)),
             prior_scale_null = list(x = prior("point", list(0), prior_weights = 6)),
             sample = 500L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
  expect_equal(hypothesis(fit, "exp(intercept) > 0.15", include_probabilities = TRUE)$prior_prob_alt, .6)
  expect_true(subset(hypothesis_quantities(fit), alias == "exp(intercept)")$direction_test)
  # at the mean of the predictor, the slope does not matter and the SD is a single value
  expect_false(subset(hypothesis_quantities(fit), alias == "tau")$direction_test)
})

test_that("equal points of a prior are on the same side of a bound", {
  set.seed(8)
  d <- data.frame(study = rep(seq_len(6), each = 2), yi = rnorm(12, 0, .3), vi = .04)
  points <- function(x) BayesTools::bt_mixture(lapply(x, function(at) prior("point", list(at))))
  for (tau in list(c(.1, .3), c(.3, .1))) {
    # tau(between) is .03, .09, .09 or .27
    fit <- brma(yi = yi, vi = vi, data = d, measure = "SMD", cluster = study, prior_effect = prior("point", list(0)),
                prior_heterogeneity = points(tau), prior_heterogeneity_allocation = points(c(.09, .81)),
                sample = 500L, chains = 1L, adapt = 100L, burnin = 100L, seed = 3L, silent = TRUE, convergence_checks = NULL)
    draws <- .analysis(fit)$draws
    above <- mean(draws[, "tau"] == .3 & draws[, "rho"] == .81)
    below <- mean(draws[, "tau"] == .1 & draws[, "rho"] == .09)
    region <- function(statement) unlist(as.data.frame(hypothesis(fit, statement, include_probabilities = TRUE))[c("prior_prob_alt", "posterior_prob_alt")])
    for (name in c("tau(between) %s 0.09", "tau2(between) %s 0.0081")) {
      expect_equal(unname(region(sprintf(name, ">"))), c(.25, above), info = name)
      expect_equal(unname(region(sprintf(name, ">="))), c(.75, 1 - below), info = name)
    }
    # and one spike in the plots
    for (name in c("tau(between)", "tau2(between)")) {
      at <- c(.03, .09, .27)^(if (name == "tau(between)") 1 else 2)
      for (type in c("prior", "posterior")) {
        spikes <- prepare_plot(fit, type, name)$payload$spikes
        spikes <- spikes[order(spikes$x), ]
        expect_equal(spikes$x, at, info = paste(type, name))
        expect_equal(spikes$mass, if (type == "prior") c(.25, .5, .25) else c(below, 1 - above - below, above), info = paste(type, name))
      }
    }
    expect_equal(unname(region("(tau(between) >= 0.09) & (tau(between) < 0.2)")), c(.5, 1 - above - below))
  }
})

test_that("points of the within-cluster SD that differ by rounding are one", {
  set.seed(8)
  d <- data.frame(study = rep(seq_len(6), each = 2), yi = rnorm(12, 0, .3), vi = .04)
  points <- function(x) BayesTools::bt_mixture(lapply(x, function(at) prior("point", list(at))))
  # .1^2 * .05 and .2^2 * .0125 are both .0005
  fit <- brma(yi = yi, vi = vi, data = d, measure = "SMD", cluster = study, prior_effect = prior("point", list(0)),
              prior_heterogeneity = points(c(.1, .2)), prior_heterogeneity_allocation = points(c(.95, .9875)),
              sample = 500L, chains = 1L, adapt = 100L, burnin = 100L, seed = 3L, silent = TRUE, convergence_checks = NULL)
  draws <- .analysis(fit)$draws
  middle <- mean((draws[, "tau"] == .1) == (draws[, "rho"] == .95))
  above <- mean(draws[, "tau"] == .2 & draws[, "rho"] == .95)
  region <- hypothesis(fit, "tau2(within) >= 0.0005", include_probabilities = TRUE)
  expect_equal(c(region$prior_prob_alt, region$posterior_prob_alt), c(.75, middle + above))
  spikes <- function(type) prepare_plot(fit, type, "tau2(within)")$payload$spikes
  expect_equal(sort(spikes("prior")$mass), c(.25, .25, .5))
  expect_equal(spikes("posterior")$mass[order(spikes("posterior")$x)], c(1 - middle - above, middle, above))
  # a sum that cancels is zero
  expect_equal(.point_masses(c(0, -.2 + .3 / 3 + .3 / 3, .2), c(.5, .3, .2))$mass, c(.8, .2))
})

test_that("the SD of an only block is tested with every structure and scale formula", {
  set.seed(9)
  d <- data.frame(study = rep(seq_len(12), each = 2), x = rep(c(-1, 1), 12), yi = rnorm(24, 0, .3), vi = .04)
  half <- prior("normal", list(0, .2), list(0, Inf))
  fit <- function(random, scale) brma.mv(
    yi = yi, V = vi, data = d, measure = "SMD", random = random, scale = scale, prior_effect = prior("point", list(0)),
    prior_heterogeneity = half, standardize_continuous_predictors = FALSE, sample = 300L, chains = 1L, adapt = 100L, burnin = 100L,
    seed = 4L, silent = TRUE, convergence_checks = NULL)
  for (random in list(~ 1 | study, ~ id(1 + x | study), ~ us(1 + x | study))) {
    for (scale in list(NULL, ~ 1)) {
      only <- fit(random, scale)
      expected <- mean(.analysis(only)$draws[, "tau"] > .1)
      for (statement in c("tau(study) > 0.1", "study: tau > 0.1", "tau2(study) > 0.01", "study: tau2 > 0.01")) {
        region <- hypothesis(only, statement, include_probabilities = TRUE)
        expect_equal(region$prior_prob_alt, 2 * stats::pnorm(-.5), info = paste(deparse(random), statement))
        expect_equal(region$posterior_prob_alt, expected, info = paste(deparse(random), statement))
      }
    }
    varying <- fit(random, ~ x)
    # the predictor has mean zero, so the SD at the intercept is the root
    expected <- mean(.analysis(varying)$draws[, "tau"] > .1)
    for (statement in c("tau(study) > 0.1", "study: tau > 0.1", "tau2(study) > 0.01")) {
      region <- hypothesis(varying, statement, include_probabilities = TRUE)
      expect_equal(region$prior_prob_alt, 2 * stats::pnorm(-.5), info = paste(deparse(random), statement))
      expect_equal(region$posterior_prob_alt, expected, info = paste(deparse(random), statement))
    }
    expect_no_error(prepare_plot(varying, "posterior", "tau2(study)", standardized_coefficients = TRUE))
  }
})

test_that("the SD of a predictor centered up to rounding is tested", {
  set.seed(3)
  d <- data.frame(x = seq(-1.5, 1.5, length.out = 24), vi = .04)
  d$x <- d$x - mean(d$x) + 1e-16
  d$yi <- rnorm(24, 0, .4)
  fit <- brma(yi = yi, vi = vi, data = d, measure = "SMD", scale = ~ x, sample = 500L, chains = 1L, adapt = 100L, burnin = 100L,
              seed = 1L, silent = TRUE, convergence_checks = NULL)
  expect_equal(hypothesis(fit, "tau > 0.2")$BF, hypothesis(fit, "tau > 0.2", standardized_coefficients = TRUE)$BF)
})

test_that("the shares of separate SDs are points where both SDs are", {
  set.seed(10)
  d <- data.frame(study = rep(seq_len(12), each = 2), x = rep(c(-1, 1), 12), row = 1:24, yi = rnorm(24, 0, .3), vi = .04)
  point <- function(x, weight) prior("point", list(x), prior_weights = weight)
  for (other in list(point(.2, 4), prior("normal", list(0, .2), list(0, Inf), prior_weights = 4))) {
    # alone, and next to another random effect
    for (random in list(~ us(1 + x | study), list(study = ~ us(1 + x | study), row = ~ 1 | row))) {
      fit <- brma.mv(yi = yi, V = vi, data = d, measure = "SMD", random = random, prior_effect = prior("point", list(0)),
                     prior_heterogeneity = BayesTools::prior_random(sd = BayesTools::bt_mixture(list(point(.1, 6), other))),
                     standardize_continuous_predictors = FALSE, sample = 500L, chains = 1L, adapt = 100L, burnin = 100L, seed = 4L,
                     silent = TRUE, convergence_checks = NULL)
      a <- .analysis(fit)
      ids <- (if (is.list(random)) a$mv$components[[1L]] else a$mv$structure)$axis_ids
      sds <- a$draws[, ids]
      states <- vapply(ids, function(id) !is.na(.point_state(a, id)), logical(nrow(sds)))
      share <- round((sds[, 2L]^2 / rowSums(sds^2))[rowSums(states) == 2L], 8)
      expected <- as.numeric(table(share)) / nrow(sds)
      for (name in c("tau2_prop(x)", "tau_mult(x)", "tau2_mult(x)")) {
        if (is.list(random)) name <- paste("study:", name)
        spikes <- prepare_plot(fit, "posterior", name)$payload$spikes
        expect_equal(spikes$mass[order(spikes$x)], expected, info = name)
      }
    }
  }
})

test_that("tables, draws, plots and tests of SDs with a scale formula agree", {
  set.seed(3)
  d <- data.frame(study = rep(seq_len(8), each = 3), x = rep(c(-1, 0, 1), 8), vi = .03, row = 1:24)
  d$yi <- rnorm(24, .1, .3)
  half <- prior("normal", list(0, .5), list(0, Inf))
  settings <- list(measure = "SMD", prior_effect = prior("point", list(0)), prior_heterogeneity = half,
                   sample = 200L, chains = 1L, adapt = 100L, burnin = 100L, seed = 4L, silent = TRUE, convergence_checks = NULL)
  mv <- function(random, scale, data) do.call(brma.mv, c(list(yi = quote(yi), V = quote(vi), data = data, random = random, scale = scale), settings))
  specifications <- list(
    nested = function(data) mv(~ 1 | study/row, ~ x, data),
    slopes = function(data) mv(~ us(1 + x | study), ~ x, data),
    listed = function(data) mv(list(a = ~ 1 | study/row), list(a = ~ x), data),
    several = function(data) mv(list(study = ~ us(1 + x | study), row = ~ 1 | row), list(study = ~ x), data),
    cluster = function(data) do.call(brma, c(list(yi = quote(yi), vi = quote(vi), data = data, cluster = quote(study), scale = ~ x), settings)))
  for (name in names(specifications)) for (shift in c(0, 1)) {
    fit <- specifications[[name]](transform(d, x = x + shift))
    a <- .analysis(fit)
    draws <- unclass(as_draws_matrix(fit, include_auxiliary = TRUE))
    if (name == "cluster") {
      sd <- a$draws[, "tau"]
      draws <- cbind(tau = sd, "tau(between)" = sd * sqrt(draws[, "rho"]), "tau(within)" = sd * sqrt(1 - draws[, "rho"]), "tau2(between)" = sd^2 * draws[, "rho"])
    }
    labels <- grep("^(.*: )?tau2?(_total|_common|\\(.*\\))?$", colnames(draws), value = TRUE)
    expect_gt(length(labels), 3L)
    tested <- 0L
    for (label in labels) {
      info <- paste(name, shift, label)
      expect_equal(.density_values(fit, a, .plot_selector(a, label), FALSE, FALSE)$values, unname(draws[, label]), info = info, ignore_attr = TRUE)
      at <- signif(stats::median(draws[, label]), 2)
      region <- tryCatch(hypothesis(fit, paste(label, ">", at), include_probabilities = TRUE),
                         RoBMA_density_method_unavailable = function(e) NULL)
      if (is.null(region)) next
      tested <- tested + 1L
      expect_equal(region$posterior_prob_alt, mean(draws[, label] > at), info = info)
    }
    expect_gt(tested, 0L)
    if (name %in% c("nested", "listed", "cluster")) expect_equal(tested, length(labels), info = name)
  }
})

test_that("every coefficient that the summary prints works in tests and plots", {
  set.seed(7)
  d <- data.frame(x = exp(rnorm(36)), k = rep(c(2, 4, 6), 12), f = rep(c("a", "b"), 18), v = rep(c("pre", "post-1", "post-2"), each = 12), vi = .04)
  d$yi <- rnorm(36, .1 * log(d$x), .3)
  own <- function(...) brma(yi, vi, data = d, measure = "SMD", ..., sample = 150L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L,
                            silent = TRUE, convergence_checks = NULL)
  fits <- list(
    own(mods = ~ log(x) + factor(k), scale = ~ log(x) + factor(k)),
    own(mods = ~ poly(x, 2) * f, set_contrast_factor_predictors = "treatment"),
    own(mods = ~ v, scale = ~ poly(x, 2)))
  tested <- lapply(fits, function(fit) {
    unlist(lapply(c(mods = "mods", scale = "scale"), function(component) {
      a <- .analysis(fit)
      design <- if (component == "mods") a$design else a$scale
      if (is.null(design)) return(NULL)
      unlist(lapply(setdiff(unique(design$terms), "intercept"), function(term) {
        shown <- if (component == "mods") .display(fit, term, standardized = FALSE) else .scale_display(a, FALSE)[[term]]
        for (j in seq_along(shown$labels)) {
          label <- shown$labels[j]
          at <- signif(stats::median(shown$values[, j]), 2)
          expected <- mean(shown$values[, j] > at)
          for (name in c(label, paste0("`", label, "`"))) {
            test <- hypothesis(fit, paste(name, ">", at), component = component, include_probabilities = TRUE)
            expect_equal(test$posterior_prob_alt, expected, info = name)
          }
          for (kind in c("posterior", "prior")) {
            groups <- unique(prepare_plot(fit, kind, label, component = component)$payload$curves$group)
            expect_length(groups, 1L)
          }
        }
        shown$labels
      }))
    }))
  })
  expect_true(all(c("log(x)", "factor(k)[6]", "poly(x, 2)1", "poly(x, 2)2:f[b]", "v[pre]") %in% unlist(tested)))
  expect_true(all(tested[[1L]] %in% unlist(lapply(summary(fits[[1L]])$tables, rownames))))
})

test_that("the scale coefficients of a random effect have one printed name in tests, plots and model tables", {
  set.seed(5)
  d <- data.frame(study = rep(1:10, each = 3), row = 1:30, x = rnorm(30, 2, 1.5), f = rep(c("a", "b", "c"), 10), vi = .05)
  d$yi <- .3 + .1 * d$x + rnorm(30, 0, .3)
  settings <- list(data = d, measure = "SMD", random = list(study = ~ 1 | study, row = ~ 1 | row), sample = 200L, chains = 1L,
                   adapt = 200L, burnin = 200L, seed = 2L, silent = TRUE, convergence_checks = NULL)
  fit <- do.call(brma.mv, c(list(quote(yi), quote(vi), scale = list(study = ~ poly(x, 2) + f)), settings))
  for (name in c("poly(x, 2)1", "f[b]")) {
    short <- hypothesis(fit, paste(name, "> 0.1"), include_probabilities = TRUE)
    long <- hypothesis(fit, paste0("study: ", name, " > 0.1"), include_probabilities = TRUE)
    expect_equal(short$posterior_prob_alt, long$posterior_prob_alt, info = name)
    for (kind in c("posterior", "prior")) {
      expect_equal(prepare_plot(fit, kind, name)$payload$curves, prepare_plot(fit, kind, paste0("study: ", name))$payload$curves, info = name)
    }
  }
  # A name that several random effects share needs its random effect
  both <- do.call(brma.mv, c(list(quote(yi), quote(vi), scale = list(study = ~ x, row = ~ x)), settings))
  expect_error(hypothesis(both, "x > 0"), "Use 'study: x' or 'row: x'", class = "RoBMA_error")
  expect_error(prepare_plot(both, "prior", "x"), "Use 'study: x' or 'row: x'", class = "RoBMA_error")
  # Model tables and coefficients use the name of the scale table
  averaged <- do.call(BMA.mv, c(list(quote(yi), quote(vi), scale = list(study = ~ x)), settings))
  expect_output(print(summary_models(averaged)), "Scale: study: x", fixed = TRUE)
  expect_true(all(c("(log_tau) study: x (inclusion)", "(log_tau) study: x") %in% names(coef(averaged))))
  expect_identical(prepare_plot(averaged, "posterior", "tau(study)")$payload$xlab_default, "tau(study)")
  expect_identical(prepare_plot(averaged, "posterior", "study: x")$payload$xlab_default, "Heterogeneity: study: x")
  expect_true(all(c("tau(study)", "Scale: study: x") %in% prepare_plot(averaged, "models")$payload$cells$label))
  # Several pooled SDs keep the title of a single one
  expect_output(print(pooled_heterogeneity(fit)), "Pooled Heterogeneity\n", fixed = TRUE)
})

test_that("plots and tests without an answer name the way to ask", {
  set.seed(5)
  d <- data.frame(x = exp(rnorm(30)), f = rep(c("a", "b"), 15), vi = .04)
  d$yi <- rnorm(30, .2, .3)
  settings <- list(quote(yi), quote(vi), data = d, measure = "SMD", sample = 200L, chains = 1L, adapt = 200L, burnin = 200L,
                   seed = 2L, silent = TRUE, convergence_checks = NULL)
  means <- marginal_means(do.call(brma, c(settings, list(mods = ~ x, scale = ~ x))))
  # Marginal means belong to the location, also when the scale has the same terms
  for (name in c("intercept", "x")) expect_gt(nrow(prepare_plot(means, "prior", name)$payload$curves), 0L)
  expect_error(prepare_plot(means, "marginal_means", "x[1SD]"), "Use 'x'", class = "RoBMA_error")
  # f:log(x) without log(x) has no coefficients in original units
  open <- do.call(brma, c(settings, list(mods = ~ f:log(x))))
  for (request in list(function() hypothesis(open, "intercept > 0"), function() prepare_plot(open, "posterior", "intercept"))) {
    expect_error(request(), "standardized_coefficients = TRUE", class = "RoBMA_error")
  }
  expect_s3_class(hypothesis(open, "intercept > 0.2", standardized_coefficients = TRUE), "bt_table")
  selected <- do.call(RoBMA, settings)
  expect_error(hypothesis(selected, "omega[0.05,0.5] < 1"), "cannot be tested", class = "RoBMA_error")
  expect_error(prepare_plot(selected, "prior", "omega[0.05,0.5]"), "parameter = 'omega'", class = "RoBMA_error")
})

test_that("tests and plots of a name select the quantity that the tables give it", {
  set.seed(5)
  d <- data.frame(study = rep(1:12, each = 4), row = 1:48, x = runif(48, 1, 5), f = rep(c("a", "b", "c", "d"), 12), k = rep(c(2, 4, 6), 16), vi = .025)
  d$yi <- .1 + .35 * log(d$x) + rnorm(48, 0, .2)
  d$u <- d$x - mean(d$x)
  d$year <- rep(1:4, 12)
  settings <- list(measure = "SMD", sample = 200L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
  own <- function(..., data = d, fun = brma) do.call(fun, c(list(quote(yi), quote(vi), data = data, ...), settings))
  mv <- function(..., data = d, random = list(study = ~ 1 | study, row = ~ 1 | row), fun = brma.mv) {
    do.call(fun, c(list(quote(yi), quote(vi), data = data, random = random, ...), settings))
  }
  draws_of <- function(fit) unclass(as_draws_matrix(fit, include_auxiliary = TRUE))
  above <- function(fit, name, at, ...) hypothesis(fit, paste(name, ">", at), include_probabilities = TRUE, ...)$posterior_prob_alt
  traced <- function(fit, name) unname(prepare_plot(fit, "diagnostic", name)$payload$values$y)
  curves <- function(...) unique(as.character(prepare_plot(...)$payload$curves$group))

  # a random effect with the name of its slope
  same <- mv(random = list(u = ~ us(1 + u | study)), scale = list(u = ~ x))
  draws <- draws_of(same)
  expect_error(hypothesis(same, "tau(u) > 0.1"), "coefficients of a random effect", class = "RoBMA_density_method_unavailable")
  expect_equal(traced(same, "tau(u)"), unname(draws[, "tau(u)"]))
  expect_equal(traced(same, "u: tau"), unname(draws[, "tau_common"]))
  expect_equal(above(same, "tau_common", .15), mean(draws[, "tau_common"] > .15))
  for (name in c("tau_common", "u: tau")) expect_identical(curves(same, "prior", name), "tau_common", info = name)
  expect_match(capture.output(print(summary_heterogeneity(same))), "tau_common corresponds to the scale formula intercept", fixed = TRUE, all = FALSE)

  # an interaction with the name of a random effect
  years <- mv(mods = ~ year * x, random = list(year = ~ 1 | year, study = ~ 1 | study), scale = list(year = ~ x))
  draws <- unclass(as_draws_matrix(years, standardized_coefficients = TRUE))
  expect_equal(above(years, "year:x", .1, standardized_coefficients = TRUE), mean(draws[, "mu_year__xXx__x"] > .1))
  expect_equal(above(years, "year: x", .1, standardized_coefficients = TRUE), mean(draws[, "log_tau_year_x"] > .1))
  expect_identical(curves(years, "posterior", "year:x"), "year:x")
  expect_identical(curves(years, "posterior", "year: x"), "year: x")
  expect_no_error(summary(years))

  # the only random effect, with a common scale formula and one of its own
  for (only in list(mv(random = ~ 1 | study, scale = ~ x), mv(random = list(study = ~ 1 | study), scale = list(study = ~ x)))) {
    shown <- as.data.frame(summary_heterogeneity(only))
    draws <- draws_of(only)
    for (name in c("tau", "tau(study)", "study: tau")) {
      expect_equal(mean(traced(only, name)), shown$Mean[1L], info = name)
      at <- signif(stats::median(traced(only, name)), 2)
      expect_equal(above(only, name, at), mean(traced(only, name) > at), info = name)
      expect_equal(above(only, sub("tau", "tau2", name), at^2), mean(traced(only, name) > at), info = name)
      expect_length(curves(only, "posterior", name), 1L)
      expect_length(curves(only, "prior", name), 1L)
    }
    if (is.null(.analysis(only)$component_scale)) {
      expect_equal(above(only, "tau(study)", at, component = "scale"), above(only, "tau(study)", at))
      expect_equal(above(only, "tau2(study)", at^2, component = "scale"), above(only, "tau(study)", at))
    }
  }
  # but the SD of a coefficient has the units of its predictor
  slope <- mv(random = ~ id(0 + u | study), scale = ~ x)
  draws <- unclass(as_draws_matrix(slope))
  expect_equal(above(slope, "tau(u)", .1), mean(draws[, "tau(u)"] > .1))
  # also if the random effect has the name of the slope
  for (formula in list(~ u, ~ x, list(u = ~ x))) {
    slope <- mv(random = list(u = ~ id(0 + u | study)), scale = formula)
    draws <- unclass(as_draws_matrix(slope))
    for (name in c("tau", "tau(u)")) {
      at <- signif(stats::median(draws[, name]), 2)
      expect_equal(mean(traced(slope, name) > at), mean(draws[, name] > at), info = name)
      if (name == "tau" || !is.list(formula)) expect_equal(above(slope, name, at), mean(draws[, name] > at), info = name)
      else expect_error(hypothesis(slope, paste(name, ">", at)), class = "RoBMA_error")
    }
  }
  fixed <- mv(random = list(u = ~ id(0 + u | study)), prior_heterogeneity = prior("point", list(.3)))
  for (type in c("prior", "posterior")) {
    expect_equal(unique(prepare_plot(fixed, type, "tau(u)", standardized_coefficients = FALSE)$payload$spikes$x), .3 / stats::sd(d$u), info = type)
    expect_equal(unique(prepare_plot(fixed, type, "u: tau", standardized_coefficients = FALSE)$payload$spikes$x), .3, info = type)
  }
  expect_identical(curves(mv(random = ~ id(0 + u | study), scale = ~ x), "prior", "tau(u)", standardized_coefficients = FALSE), "tau(u)")
  crossed <- mv(random = ~ id(0 + f:g | study), data = transform(d, g = rep(c("a", "b"), each = 4, length.out = 48)))
  expect_equal(prepare_plot(crossed, "prior", "tau(f[b]:g[b])")$payload$curves$y, prepare_plot(crossed, "prior", "tau")$payload$curves$y)
  common <- mv(mods = ~ f, random = ~ id(0 + u:f | study), prior_heterogeneity = prior("point", list(.3)), set_contrast_factor_predictors = "meandif")
  shown <- as.data.frame(summary_heterogeneity(common))
  expected <- .3 / stats::sd(d$u)
  expect_equal(shown$Mean[shown$parameter == "tau(u:f)"], expected)
  expect_equal(shown$Mean[shown$parameter == "tau2(u:f)"], expected^2)
  expect_equal(unname(unclass(as_draws_matrix(common))[1L, "tau(u:f)"]), expected)
  for (type in c("prior", "posterior")) {
    expect_equal(unique(prepare_plot(common, type, "tau(u:f)", standardized_coefficients = FALSE)$payload$spikes$x), expected, info = type)
  }
  # polynomials without their lower-order terms, and coefficients without a common unit
  week <- transform(d, week = rep(c(0, 6, 12), 16))
  slopes <- mv(mods = ~ f, random = ~ id(0 + poly(x, 2):week:f | study), data = week, prior_heterogeneity = prior("point", list(.3)),
               set_contrast_factor_predictors = "meandif")
  expect_equal(unname(unclass(as_draws_matrix(slopes))[1L, paste0("tau(poly(x, 2)", 1:2, ":week:f)")]),
               rep(.3 / stats::sd(stats::poly(d$x, 2)[, 1L]) / stats::sd(week$week), 2L))
  # each column of a polynomial has its own SD in original units
  names <- paste0("tau(poly(x, 2, raw = TRUE)", 1:2, ":f)")
  slopes <- mv(mods = ~ f, random = ~ id(0 + poly(x, 2, raw = TRUE):f | study), prior_heterogeneity = prior("point", list(.3)), set_contrast_factor_predictors = "meandif")
  expect_equal(as.data.frame(summary_heterogeneity(slopes))$Mean, c(.3, .3^2))
  expect_true("tau" %in% as.data.frame(summary(slopes))$parameter)
  expected <- .3 / c(stats::sd(d$x), stats::sd(d$x^2))
  expect_equal(unname(unclass(as_draws_matrix(slopes))[1L, names]), expected)
  for (type in c("prior", "posterior")) for (i in 1:2) {
    expect_equal(unique(prepare_plot(slopes, type, names[i], standardized_coefficients = FALSE)$payload$spikes$x), expected[i])
    expect_equal(unique(prepare_plot(slopes, type, names[i], standardized_coefficients = TRUE)$payload$spikes$x), .3)
  }
  slopes <- mv(mods = ~ f, random = ~ us(1 + poly(x, 2, raw = TRUE):f | study), set_contrast_factor_predictors = "meandif")
  names <- colnames(as_draws_matrix(slopes))
  expect_false("rho(intercept,poly(x, 2, raw = TRUE):f[a])" %in% names)
  expect_true("rho_total(intercept,poly(x, 2, raw = TRUE):f)" %in% names)
  # with separate SD priors, the overall SD and correlation stand for those without a common unit
  slopes <- mv(mods = ~ f, random = ~ us(1 + poly(x, 2, raw = TRUE):f | study), set_contrast_factor_predictors = "meandif",
               prior_heterogeneity = prior_random(sd = prior("gamma", list(2, 6))))
  total <- "rho_total(intercept,poly(x, 2, raw = TRUE):f)"
  expect_equal(as.data.frame(summary_heterogeneity(slopes))$parameter, c("tau", "tau2", total))
  rows <- as.data.frame(summary(slopes))$parameter
  expect_equal(grep("^(tau|rho)", rows, value = TRUE), c("tau_common", "tau(intercept)", total))
  # levels coded by R share one SD
  levels <- mv(mods = ~ f, random = ~ id(0 + f | study), set_contrast_factor_predictors = "meandif", formula_parsing = "R")
  draws <- unclass(as_draws_matrix(levels))
  expect_equal(draws[, "tau(f)"], draws[, "tau"])
  slopes <- mv(mods = ~ f, random = ~ id(0 + poly(x, 2, raw = TRUE):f | study), prior_heterogeneity = prior("point", list(.3)),
               set_contrast_factor_predictors = "meandif", formula_parsing = "R")
  name <- "tau(poly(x, 2, raw = TRUE)2:f[a])"
  expected <- .3 / stats::sd(d$x^2)
  expect_equal(unname(unclass(as_draws_matrix(slopes))[1L, name]), expected)
  expect_equal(unique(prepare_plot(slopes, "prior", name, standardized_coefficients = FALSE)$payload$spikes$x), expected)
  for (term in c("u:f", "poly(x, 2)")) {
    slopes <- mv(random = stats::as.formula(paste("~ id(0 +", term, "| study)")), prior_heterogeneity = prior("point", list(.3)))
    draws <- unclass(as_draws_matrix(slopes))
    shown <- unique(prepare_plot(slopes, "prior", paste0("tau(", term, ")"), standardized_coefficients = FALSE)$payload$spikes$x)
    expect_equal(shown, unname(draws[1L, setdiff(colnames(draws)[startsWith(colnames(draws), "tau(")], "tau(intercept)")[1L]]), info = term)
  }

  # SDs whose prior is a point are points, and a slope moves the scale intercept
  point <- function(x) prior("point", list(x))
  for (x in list(rep(-1:1, 16), as.numeric(scale(d$x)), d$x)) {
    centered <- abs(mean(x)) < 1e-10
    data <- d
    data$x <- x
    alone <- mv(random = list(study = ~ 1 | study), scale = list(study = ~ x), prior_scale = list(study = list(intercept = point(.3))), data = data)
    expect_equal(prepare_plot(alone, "posterior", "tau")$payload$spikes$x, .3)
    panel <- prepare_plot(alone, "posterior", "exp(intercept)")$payload
    if (centered) expect_equal(panel$spikes$x, .3) else expect_gt(nrow(panel$curves), 1L)
    fixed <- mv(scale = list(study = ~ x), prior_scale = list(study = list(intercept = point(.3))), prior_heterogeneity = point(.2), data = data)
    clustered <- own(scale = ~ x, cluster = quote(study), prior_heterogeneity = point(.3), prior_heterogeneity_allocation = point(.5), data = data)
    expected <- list(tau_total = sqrt(.13), tau2_total = .13, "tau2_prop(study)" = 9 / 13, "tau(between)" = .3 * sqrt(.5), "tau2 [within]" = .045)
    for (name in names(expected)) {
      fit <- if (grepl("between|within", name)) clustered else fixed
      panel <- prepare_plot(fit, "posterior", name)$payload
      expect_equal(panel$spikes$x, expected[[name]], info = name)
    }
  }
})

test_that("a hypothesis can contain every name that the tables print", {
  set.seed(5)
  d <- data.frame(study = rep(1:12, each = 4), row = 1:48, x = runif(48, 1, 5), f = rep(c("a", "b", "c", "d"), 12), k = rep(c(2, 4, 6), 16), vi = .025)
  d$yi <- .1 + .35 * log(d$x) + rnorm(48, 0, .2)
  d$u <- d$x - mean(d$x)
  settings <- list(measure = "SMD", sample = 200L, chains = 1L, adapt = 100L, burnin = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
  own <- function(..., fun = brma) do.call(fun, c(list(quote(yi), quote(vi), data = d, ...), settings))
  mv <- function(..., random = list(study = ~ 1 | study, row = ~ 1 | row), fun = brma.mv) {
    do.call(fun, c(list(quote(yi), quote(vi), data = d, random = random, ...), settings))
  }
  above <- function(object, statement) hypothesis(object, statement, include_probabilities = TRUE)$posterior_prob_alt
  curves <- function(...) unique(as.character(prepare_plot(...)$payload$curves$group))
  fit <- mv(mods = ~ I(u > 0) + log(x) + factor(k), scale = list(study = ~ factor(k) + log(x) + poly(u, 2)))
  located <- .plot_values(fit, .analysis(fit), "I(u > 0)")$values[, 1L]
  shown <- function(term) .plot_values(fit, .analysis(fit), paste0("scale:study:", term))$values
  k <- shown("factor(k)")
  p <- shown("poly(u, 2)")
  expect_equal(above(fit, "I(u > 0)[TRUE] > 0"), mean(located > 0))
  expect_equal(above(fit, "(mu) I(u > 0)[TRUE] > -0.1"), mean(located > -.1))
  expect_equal(above(fit, "I(u > 0)[TRUE] < -0.2 | I(u > 0)[TRUE] > -0.1"), mean(located < -.2 | located > -.1))
  expect_equal(above(fit, "study: factor(k)[6] - study: factor(k)[4] > 0"), mean(k[, 2L] - k[, 1L] > 0))
  expect_equal(above(fit, "poly(u, 2)1 - poly(u, 2)2 > 0"), mean(p[, 1L] - p[, 2L] > 0))
  expect_equal(above(fit, "2 * poly(u, 2)1 > 1"), mean(2 * p[, 1L] > 1))
  expect_equal(above(fit, "(log_tau) exp(intercept) > 0.1"), above(fit, "study: exp(intercept) > 0.1"))
  expect_equal(above(fit, "2 * study: exp(intercept) > 0.2"), above(fit, "study: exp(intercept) > 0.1"))
  # by component, in plots
  expect_identical(curves(fit, "posterior", parameter_scale = "poly(u, 2)"), c("study: poly(u, 2)1", "study: poly(u, 2)2"))
  expect_identical(curves(fit, "posterior", parameter_scale = "factor(k)[4]"), "study: factor(k)[4]")
  expect_identical(curves(fit, "posterior", parameter_mods = "factor(k)[4]"), "factor(k)[4]")
  expect_identical(curves(fit, "posterior", parameter_mods = "I(u > 0)[TRUE]"), "I(u > 0)[TRUE]")

  # a coefficient of a term by the prefix of its component
  both <- own(mods = ~ poly(u, 2), scale = ~ poly(u, 2))
  for (name in c("(log_tau) poly(u, 2)1", "log_tau_poly(u, 2)1", "scale:poly(u, 2)1")) {
    expect_equal(above(both, paste(name, "> 0")), hypothesis(both, "poly(u, 2)1 > 0", component = "scale", include_probabilities = TRUE)$posterior_prob_alt, info = name)
  }
  for (component in c("auto", "mods", "location")) {
    expect_equal(hypothesis(both, "mu_poly(u, 2)1 > 0.8", component = component, include_probabilities = TRUE)$posterior_prob_alt,
                 above(both, "(mu) poly(u, 2)1 > 0.8"), info = component)
  }
  # unless a predictor has that name
  data <- transform(d, mu_f = rep(c("a", "b"), each = 24), log_tau_f = rep(c("a", "b"), each = 24))
  data$yi <- data$yi + (data$mu_f == "b")
  prefixed <- do.call(brma, c(list(quote(yi), quote(vi), mods = ~ f + mu_f, data = data), settings))
  for (name in c("mu_f[b]", "(mu) mu_f[b]")) expect_equal(above(prefixed, paste(name, "> 1")), above(prefixed, "mu_f{1} > 1"), info = name)
  prefixed <- do.call(brma, c(list(quote(yi), quote(vi), mods = ~ log_tau_f, scale = ~ f, data = data), settings))
  expect_equal(above(prefixed, "log_tau_f[b] > 1"), above(prefixed, "log_tau_f{1} > 1"))
  prefixed <- do.call(brma, c(list(quote(yi), quote(vi), mods = ~ f + mu_f, data = data), settings))
  expect_identical(as.data.frame(hypothesis(prefixed, "2 * mu_f > 0"))$BF10, Inf)
  for (name in c("mu_f[c]", 'mu_f["b\\"]"]')) expect_error(hypothesis(prefixed, paste(name, "> 0")), class = "RoBMA_input_error")
  prefixed <- do.call(brma, c(list(quote(yi), quote(vi), mods = ~ f * u + u * mu_f, data = data), settings))
  expect_equal(above(prefixed, "mu_f[b]:u > 0"), above(prefixed, "u:mu_f[b] > 0"))
  prefixed <- do.call(brma.mv, c(list(quote(yi), quote(vi), mods = ~ f, random = ~ 1 | study, scale = list(study = ~ mu_f), data = transform(data, mu_f = f)), settings))
  expect_equal(above(prefixed, "mu_f[c] - mu_f[b] > 0"), above(prefixed, "study: mu_f[c] - study: mu_f[b] > 0"))

  # an interaction of the moderators next to a scale coefficient of that name
  data <- transform(d, year = rep(1:4, 12))
  named <- do.call(brma.mv, c(list(quote(yi), quote(vi), mods = ~ year * x, data = data, random = list(year = ~ 1 | year, study = ~ 1 | study),
                                   scale = list(year = ~ x)), settings))
  scaled <- hypothesis(named, "year:x > 0.1", component = "scale", include_probabilities = TRUE)$posterior_prob_alt
  expect_equal(scaled, above(named, "year: x > 0.1"))
  expect_false(scaled == above(named, "year:x > 0.1"))
  for (type in c("posterior", "prior")) expect_identical(curves(named, type, parameter_scale = "year:x"), "year: x")
  at_intercept <- hypothesis(named, "year:intercept > 0.05", component = "scale", include_probabilities = TRUE)$posterior_prob_alt
  expect_equal(at_intercept, above(named, "year: exp(intercept) > 0.05"))
  # and the interaction if a scale formula has it
  for (scale in list(list(year = ~ year * x), list(year = ~ x, study = ~ year * x), list(study = ~ year * x))) {
    named <- do.call(brma.mv, c(list(quote(yi), quote(vi), data = data, random = list(year = ~ 1 | year, study = ~ 1 | study), scale = scale), settings))
    owner <- paste0(names(scale)[length(scale)], ": year:x")
    scaled <- hypothesis(named, "year:x > 0.1", component = "scale", include_probabilities = TRUE)$posterior_prob_alt
    expect_equal(scaled, above(named, paste(owner, "> 0.1")), info = owner)
    for (type in c("posterior", "prior")) expect_identical(curves(named, type, parameter_scale = "year:x"), owner)
  }

  # a single scale, and a formula without a lower-order term
  single <- own(scale = ~ log(x) + f)
  expect_equal(above(single, "log_tau_log(x) > 0"), above(single, "(log_tau) log(x) > 0"))
  expect_equal(above(single, "(log_tau) exp(intercept) > 0.2"), above(single, "exp(intercept) > 0.2"))
  partial <- suppressMessages(mv(random = ~ 1 | study/row, scale = ~ f:log(x)))
  share <- unclass(as_draws_matrix(partial, include_auxiliary = TRUE))[, "tau2_prop(study)"]
  expect_equal(above(partial, "tau2_prop(study) > 0.3"), mean(share > .3))
  expect_error(hypothesis(partial, "exp(intercept) > 0.3"), "standardized_coefficients", class = "RoBMA_unavailable")
  expect_equal(above(partial, "tau > 0.2"), mean(.analysis(partial)$draws[, "tau"] > .2))

  # marginal means, also of some levels
  moderated <- own(mods = ~ f + log(x))
  some <- marginal_means(moderated, parameter = "f", levels = c("b", "c"))
  all <- marginal_means(moderated, parameter = "f")
  for (statement in c("f[b] > 0.45", "f[c] - f[b] > 0")) expect_equal(above(some, statement), above(all, statement), info = statement)
  expect_error(hypothesis(some, "f[a] > 0.4"), class = "RoBMA_error")
  expect_identical(curves(some, "prior", "f[b]"), "f[b]")
  expect_identical(curves(marginal_means(moderated, parameter = "log(x)"), "prior", "x[1SD]"), "x[1SD]")
  transformed <- own(mods = ~ factor(k))
  expect_identical(as.data.frame(marginal_means(transformed, parameter = "factor(k)", levels = c("4", "6")))$parameter, c("k[4]", "k[6]"))

  # the rows of the model plot
  averaged <- mv(mods = ~ factor(k) + log(x), scale = list(study = ~ f), fun = BMA.mv)
  rows <- function(...) prepare_plot(averaged, "models", ...)$payload$labels
  expect_identical(rows("factor(k)[4]"), "factor(k)[dif: 4]")
  expect_identical(rows("study: f[b]"), "Scale: study: f[dif: b]")
  expect_identical(rows("study: f[dif: b]"), "Scale: study: f[dif: b]")
  expect_true(all(c("four", "level b") %in% rows(labels = c("factor(k)[4]" = "four", "study: f[dif: b]" = "level b"))))
  expect_true("Scale: study: f" %in% rows(predictor_view = "terms"))
  scales <- list("study: factor(k)[dif: 4]" = ~ factor(k), "study: f[dif: b]:poly(u, 2)1" = ~ f + f:poly(u, 2))
  for (name in names(scales)) {
    averaged <- mv(scale = list(study = scales[[name]]), fun = BMA.mv)
    expect_identical(anyDuplicated(rows()), 0L)
    expect_identical(rows(name), paste("Scale:", name))
  }
})

test_that("a shrinkage group sets the contrasts of its own factors only", {
  d <- transform(expand.grid(f = factor(c("a", "b", "c")), b = factor(c("u", "v")), h = factor(c("p", "q", "r")), k = 1:2), yi = seq(-.2, .3, length.out = 36), vi = .04, x = sin(1:36))
  group <- function(...) prior_regularized("lasso", 1, ...)
  coding <- function(formula, priors, contrast, parsing, scale = FALSE) {
    args <- list(yi = quote(yi), vi = quote(vi), data = d, measure = "SMD", set_contrast_factor_predictors = contrast, formula_parsing = parsing, only_priors = TRUE)
    args[if (scale) c("scale", "prior_scale") else c("mods", "prior_mods")] <- list(formula, priors)
    model <- .analysis(do.call(brma, args), allow_prior = TRUE)
    lapply(Filter(length, (if (scale) model$scale else model$design)$term_contrast), unname)
  }
  for (parsing in c("declared", "R")) for (scale in c(FALSE, TRUE)) {
    check <- function(formula, priors, contrast) {
      coded <- coding(formula, priors, contrast, parsing, scale)
      expect_identical(coding(formula, rev(priors), contrast, parsing, scale), coded)
      coded
    }
    mixed <- c(f = "treatment", b = "meandif")
    pool <- group(contrast = "meandif")
    expect_identical(check(~ f + b + x, list(one = group(terms = "f"), pool = pool), mixed), list(f = "treatment", b = "meandif"))
    expect_identical(check(~ f + b + x, list(one = group(terms = "f", contrast = "orthonormal"), pool = pool), "treatment"), list(f = "orthonormal", b = "meandif"))
    expect_identical(check(~ f + b + x, list(f = prior_factor("mt", list(0, .3, 4)), pool = group(contrast = "treatment")), "orthonormal"), list(f = "meandif", b = "treatment"))
    expect_identical(check(~ f + b + x, list(x = prior("normal", list(0, 1)), pool = pool), "treatment"), list(f = "meandif", b = "meandif"))
    # an interaction has the coding of the main effects
    both <- check(~ f * b, list(f = prior_factor("mt", list(0, .3, 4)), pool = group(contrast = "treatment")), "treatment")
    expect_identical(both, list(f = "meandif", b = "treatment", "f:b" = c("meandif", "treatment")))
    expect_error(check(~ f * b, list(f = prior_factor("mt", list(0, .3, 4)), pool = group(terms = c("b", "f:b"), contrast = "treatment")), "treatment"),
                 "must preserve its fitted factor contrasts", class = "RoBMA_input_error")
    numeric <- check(~ x * f + b, list(f = prior_factor("mt", list(0, .3, 4)), pool = group(contrast = "treatment")), "orthonormal")
    expect_identical(numeric, list(f = "meandif", b = "treatment", "x:f" = "meandif"))
    # a factor without a main effect has the contrasts of the group
    expect_identical(check(~ x + x:f, list(pool = pool), "treatment")[["x:f"]], "meandif")
    free <- check(~ b + b:f, list(pool = group(contrast = "treatment")), "meandif")
    expect_identical(free, list(b = "treatment", "b:f" = c(if (parsing == "R") "independent" else "treatment", "treatment")))
    # a contrast that no factor of the group can have
    own <- list(f = prior_factor("mt", list(0, .3, 4)), b = prior_factor("mt", list(0, .3, 4)))
    expect_error(check(~ x * f, c(own["f"], list(pool = group(contrast = "treatment"))), "treatment"), "must preserve its fitted factor contrasts", class = "RoBMA_input_error")
    expect_error(check(~ f * b, c(own, list(pool = group(contrast = "treatment"))), "treatment"), "must preserve its fitted factor contrasts", class = "RoBMA_input_error")
    if (parsing == "declared") {
      expect_identical(check(~ b + b:f, list(pool = pool), "treatment"), list(b = "meandif", "b:f" = c("meandif", "meandif")))
    } else {
      expect_error(check(~ b + b:f, list(pool = pool), "treatment"), class = "RoBMA_formula_parsing_prior")
    }
    expect_error(check(~ f + b + f:h + b:h, list(one = group(terms = "f:h", contrast = "treatment"), two = group(terms = "b:h", contrast = "independent")), c(f = "treatment", b = "independent", h = "treatment")),
                 "Conflicting prior contrasts for h", class = "RoBMA_input_error")
    for (pair in list(c("treatment", "independent"), c("meandif", "orthonormal"))) {
      expect_error(check(~ x + k + x:h + k:h, list(one = group(terms = "x:h", contrast = pair[1]), two = group(terms = "k:h", contrast = pair[2])), "treatment"),
                   "Conflicting prior contrasts for h", class = "RoBMA_input_error")
    }
    # a regularized prior of one term is no group of others
    expect_identical(check(~ x + x:f, list("x:f" = pool), "treatment"), list("x:f" = "meandif"))
    expect_error(check(~ b + f:h + b:f:h, c(own["b"], list("b:f:h" = group(contrast = "treatment"))), "treatment"), "must preserve its fitted factor contrasts", class = "RoBMA_input_error")
    expect_identical(check(~ f + b, list(f = group(contrast = "independent")), "treatment"), list(f = "independent", b = "treatment"))
    expect_error(check(~ x * f, list(f = prior_factor("mt", list(0, .3, 4)), "x:f" = group(contrast = "treatment")), "treatment"),
                 "Conflicting prior contrasts|must preserve its fitted factor contrasts", class = "RoBMA_input_error")
    same <- check(~ x + k + x:h + k:h, list(one = group(terms = "x:h", contrast = "meandif"), two = group(terms = "k:h", contrast = "meandif")), "treatment")
    expect_identical(same, list("x:h" = "meandif", "k:h" = "meandif"))
  }
  # R codes a term without its main effect by level indicators, which are independent contrasts
  for (scale in c(FALSE, TRUE)) {
    centered <- list(f = prior_factor("mt", list(0, .3, 4)))
    for (formula in list(~ f / x, ~ f + f:x)) for (contrast in c("independent", "treatment")) {
      for (pool in list(pool = group(contrast = contrast), pool = group(terms = "f:x", contrast = contrast))) {
        expect_identical(coding(formula, c(centered, list(pool = pool)), "treatment", "R", scale), list(f = "meandif", "f:x" = "independent"))
      }
    }
    expect_error(coding(~ f / x, c(centered, list(pool = group(contrast = "meandif"))), "treatment", "R", scale), class = "RoBMA_formula_parsing_prior")
    # the prior of one interaction sets its contrasts
    for (stated in list(c("independent", "treatment"), c("treatment", "independent"))) {
      priors <- list(f = prior_factor("normal", list(0, .3), contrast = stated[1L]), "x:f" = prior_factor("normal", list(0, .3), contrast = stated[2L]))
      expect_identical(coding(~ x * f, priors, "meandif", "R", scale), list(f = stated[1L], "x:f" = stated[2L]))
    }
  }
  narrow <- list(pool = group(terms = "x:f", contrast = "treatment"))
  for (set in list(c(b = "treatment"), c(f = NA, b = "treatment"))) {
    expect_error(coding(~ x * f + b, narrow, set, "declared"), "Name each categorical predictor", class = "RoBMA_input_error")
  }
  expect_identical(coding(~ x * f + b, c(list(f = prior_factor("normal", list(0, .3), contrast = "treatment")), narrow), c(f = NA, b = "treatment"), "declared")[["f"]], "treatment")
  # both hypotheses are checked, and either can omit a term
  averaged <- function(alternative, null, parsing, scale, formula = ~ f * b) {
    args <- list(yi = quote(yi), vi = quote(vi), data = d, measure = "SMD", set_contrast_factor_predictors = "treatment", formula_parsing = parsing, only_priors = TRUE)
    args[if (scale) c("scale", "prior_scale", "prior_scale_null") else c("mods", "prior_mods", "prior_mods_null")] <- list(formula, alternative, null)
    if (scale) args["prior_heterogeneity_null"] <- list(NULL)
    model <- .analysis(do.call(BMA, args), allow_prior = TRUE)
    list(model$model$program, if (scale) model$scale$term_contrast else model$design$term_contrast)
  }
  narrow <- list(narrow = group(terms = "f:b", contrast = "treatment"))
  for (parsing in c("declared", "R")) for (scale in c(FALSE, TRUE)) {
    stated <- list(f = prior_factor("mt", list(0, .3, 4)), "f:b" = prior_factor("normal", list(0, .3), contrast = "treatment"))
    expect_error(averaged(stated, narrow, parsing, scale), "must preserve its fitted factor contrasts", class = "RoBMA_input_error")
    expect_error(averaged(narrow, stated, parsing, scale), "must preserve its fitted factor contrasts", class = "RoBMA_input_error")
    # a prior of the other hypothesis does not change the coding of a group
    pool <- list(pool = group(contrast = "meandif"))
    for (law in list(prior_factor("point", list(0), contrast = "treatment"), prior_factor("normal", list(0, .3), contrast = "treatment"))) {
      for (sides in list(list(pool, list("x:f" = law)), list(list("x:f" = law), pool))) {
        expect_error(averaged(sides[[1L]], sides[[2L]], parsing, scale, ~ x * f), "[Cc]onflict", class = "RoBMA_input_error")
      }
    }
    # also without a stated contrast, as one prior of all terms, and for a factor without a main effect
    point <- function(contrast) prior_factor("point", list(0), contrast = contrast)
    if (parsing == "R") {
      for (pool in list(list(pool = group()), group())) for (case in list(list(~ x * f, "x:f"), list(~ x + k + x:f + k:f, "x:f"), list(~ f * b, "f:b"))) {
        other <- function(contrast) stats::setNames(list(point(contrast)), case[[2L]])
        expect_error(averaged(pool, other("independent"), parsing, scale, case[[1L]]), "[Cc]onflict", class = "RoBMA_input_error")
        expect_error(averaged(other("independent"), pool, parsing, scale, case[[1L]]), "[Cc]onflict", class = "RoBMA_input_error")
        expect_identical(averaged(pool, other("treatment"), parsing, scale, case[[1L]])[[2L]], averaged(pool, NULL, parsing, scale, case[[1L]])[[2L]])
      }
      for (sides in list(list(list(f = prior("normal", list(0, .3)), pool = group()), list("f:x" = prior_factor("normal", list(0, .3), contrast = "independent"))),
                         list(list("f:x" = prior_factor("normal", list(0, .3), contrast = "independent")), list(pool = group())))) {
        expect_identical(averaged(sides[[1L]], sides[[2L]], parsing, scale, ~ f + f:x)[[2L]][["f:x"]], c(f = "independent"))
      }
    }
    # one prior of some terms is no group of the others
    if (parsing == "R") {
      expect_identical(averaged(group(terms = c("x", "f")), list("x:f" = prior_factor("normal", list(0, .3), contrast = "independent")), parsing, scale, ~ x * f)[[2L]][["x:f"]], c(f = "independent"))
      expect_error(averaged(list("f:x" = prior("point", list(0))), list("f:x" = prior_factor("mt", list(0, .3, 4))), parsing, scale, ~ f + f:x), if (scale) "prior_scale_null" else "prior_mods_null", class = "RoBMA_formula_parsing_prior")
      expect_error(averaged(list(pool = group(terms = "x:f", contrast = "treatment")), NULL, parsing, scale, ~ f + x:f), "Unknown shrinkage term", class = "BayesTools_structured_law_error")
    }
    # groups of both hypotheses share the contrasts
    expect_error(averaged(list(one = group(contrast = "meandif")), list(two = group(contrast = "orthonormal")), parsing, scale, ~ x + k + x:f + k:f),
                 "Conflicting prior contrasts for f", class = "RoBMA_input_error")
    pool <- list(f = prior_factor("normal", list(0, .3), contrast = "independent"), pool = group(contrast = "treatment"))
    swapped <- averaged(list("f:b" = prior_factor("normal", list(0, .3), contrast = "treatment")), pool, parsing, scale)
    expect_identical(unname(swapped[[2L]][["f:b"]]), c("independent", "treatment"))
    plain <- averaged(pool, list("f:b" = prior("normal", list(0, .3))), parsing, scale)
    expect_identical(unname(plain[[2L]][["f:b"]]), c("independent", "treatment"))
    expect_identical(averaged(pool, list("f:b" = prior_factor("normal", list(0, .3), contrast = "treatment")), parsing, scale), plain)
    expect_identical(averaged(narrow, list("f:b" = FALSE), parsing, scale), averaged(narrow, list("f:b" = NULL), parsing, scale))
    expect_identical(averaged(list("f:b" = FALSE), narrow, parsing, scale), averaged(list("f:b" = NULL), narrow, parsing, scale))
  }
  # a group and its terms stated one by one are the same model
  program <- function(...) .analysis(brma(yi = yi, vi = vi, data = d, measure = "SMD", mods = ~ f + b + x, prior_mods = list(...), only_priors = TRUE), allow_prior = TRUE)$model$program
  f <- prior_factor("mt", list(0, .3, 4))
  expect_identical(program(f = f, pool = group()), program(f = f, pool = group(terms = c("b", "x"))))
})
