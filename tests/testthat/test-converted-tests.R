# Names, priors and diagnostics of effects that several coefficients determine

half_normal <- function(sd) prior("normal", list(0, sd), list(0, Inf))
converted_tests_data <- function() {
  set.seed(12)
  n <- 36L
  data.frame(y = rnorm(n, .1, .2), se = .2, x = rnorm(n, 2), z = rnorm(n, 1.3), f = factor(rep(letters[1:3], 12L)),
             h = factor(rep(c("u", "v", "w"), each = 4L, length.out = n)), g = rep(1:12, each = 3L), o = seq_len(n))
}
converted_tests_fit <- function(random, ..., model = brma.mv, data = converted_tests_data(), sample = 160L) {
  suppressMessages(suppressWarnings(model(yi = y, V = se^2, data = data, random = random, measure = "SMD", ..., chains = 1L, sample = sample,
    burnin = 100L, adapt = 300L, seed = 5L, silent = TRUE, convergence_checks = NULL)))
}
region <- function(fit, hypothesis, ...) hypothesis(fit, hypothesis, include_probabilities = TRUE, density_method = "KDE", ...)

test_that("columns of interactions of two factors have their own tests", {
  skip_on_cran()
  fit <- converted_tests_fit(~ 1 | g, mods = ~ f * h, scale = ~ f * h, set_contrast_factor_predictors = "meandif")
  raw <- unclass(as_draws_matrix(fit, coefficient_coding = "raw"))
  for (column in c("f{1}:h{1}", "f{2}:h{1}", "f{1}:h{2}", "f{2}:h{2}")) {
    for (prefix in c("mu_", "log_tau_")) {
      draws <- raw[, paste0(prefix, column)]
      at <- signif(median(draws), 3) + 1e-4
      expect_equal(region(fit, paste0(prefix, column, " > ", at))$posterior_prob_alt, mean(draws > at), info = paste(prefix, column))
    }
  }
  # the axes have no order
  expect_equal(region(fit, "mu_h{2}:f{1} > 0")$posterior_prob_alt, mean(raw[, "mu_f{1}:h{2}"] > 0))
  expect_error(hypothesis(fit, "mu_f{3}:h{1} > 0"), "The columns of f:h are f{1}:h{1}, f{2}:h{1}", fixed = TRUE, class = "RoBMA_input_error")
  # so do the SDs of the design columns
  random <- converted_tests_fit(~ us(1 + f * x | g), set_contrast_factor_predictors = "meandif", prior_heterogeneity = prior_random(sd = half_normal(.3)))
  raw <- unclass(as_draws_matrix(random, coefficient_coding = "raw"))
  label <- grep("^tau[(]f[{]1[}][)]$", colnames(raw), value = TRUE)
  expect_length(label, 1L)
  at <- signif(median(raw[, label]), 3) + 1e-4
  expect_equal(region(random, paste0("`", label, "` > ", at))$posterior_prob_alt, mean(raw[, label] > at))
})

test_that("levels that differ by a space keep their own random effects", {
  skip_on_cran()
  d <- converted_tests_data()
  levels(d$f) <- c("reference", "Group A", "GroupA")
  fit <- converted_tests_fit(~ us(1 + f | g), data = d, set_contrast_factor_predictors = "treatment", prior_heterogeneity = prior_random(sd = half_normal(.3)))
  draws <- unclass(as_draws_matrix(fit))
  labels <- grep("^tau[(]f", colnames(draws), value = TRUE)
  expect_setequal(gsub("[\"`]", "", labels), c("tau(f[Group A])", "tau(f[GroupA])"))
  for (label in labels) {
    at <- signif(median(draws[, label]), 3) + 1e-4
    expect_equal(region(fit, paste0("`", label, "` > ", at))$posterior_prob_alt, mean(draws[, label] > at), info = label)
  }
})

test_that("an incomplete formula is the complete one with effects of zero", {
  skip_on_cran()
  zero <- prior("point", list(0))
  # coefficients of the location and the scale
  univariate <- function(...) {
    suppressMessages(suppressWarnings(brma(yi = y, sei = se, data = converted_tests_data(), measure = "SMD", ..., chains = 1L, sample = 160L,
      burnin = 100L, adapt = 300L, seed = 5L, silent = TRUE, convergence_checks = NULL)))
  }
  normal <- prior("normal", list(0, .3))
  short <- univariate(mods = ~ x:z, prior_mods = list("x:z" = normal), scale = ~ x:z, prior_scale = list("x:z" = normal))
  long  <- univariate(mods = ~ x * z, prior_mods = list(x = zero, z = zero, "x:z" = normal), scale = ~ x * z, prior_scale = list(x = zero, z = zero, "x:z" = normal))
  for (fit in list(short, long)) expect_setequal(grep("^(mu|log_tau)_", colnames(as_draws_matrix(fit)), value = TRUE),
                                                 c(t(outer(c("mu_", "log_tau_"), c("intercept", "x", "z", "x:z"), paste0))))
  d <- converted_tests_data()
  k <- mean(d$z) / (sd(d$x) * sd(d$z))
  for (test in c("mu_x > 0.2", "log_tau_x > 0.2")) for (fit in list(short, long)) {
    expect_equal(region(fit, test)$prior_prob_alt, pnorm(-.2 / (k * .3)), tolerance = 1e-6, info = test)
  }
  for (standardized in c(FALSE, TRUE)) {
    draws <- lapply(list(short, long), function(fit) unclass(as_draws_matrix(fit, standardized_coefficients = standardized)))
    own <- intersect(colnames(draws[[1L]]), colnames(draws[[2L]]))
    expect_equal(draws[[1L]][, own], draws[[2L]][, own], tolerance = 1e-10)
  }
  # the names of the draws select the same prior and posterior curves
  size <- c(x = mean(d$z), z = mean(d$x), "x:z" = 1) * .3 / (sd(d$x) * sd(d$z))
  for (term in names(size)) for (name in paste0(c("mu_", "log_tau_"), term)) for (fit in list(short, long)) {
    prior <- prepare_plot(fit, "prior", name, standardized_coefficients = FALSE)$payload$curves
    expect_equal(prior$y, dnorm(prior$x, 0, size[[term]]), tolerance = 1e-6, info = name)
    expect_identical(prepare_plot(fit, "posterior", name)$payload$labels, term)
  }
  interaction <- half_normal(.35)
  short <- converted_tests_fit(~ diag(1 + x:z | g), prior_heterogeneity = prior_random(g = random_block(terms = list(intercept = half_normal(.2), "x:z" = interaction))))
  long  <- converted_tests_fit(~ diag(1 + x * z | g), prior_heterogeneity = prior_random(g = random_block(terms = list(intercept = half_normal(.2), x = zero, z = zero, "x:z" = interaction))))
  for (name in c("tau(x)", "tau(z)", "tau(x:z)")) {
    sd <- .35 * size[[substr(name, 5L, nchar(name) - 1L)]] / .3
    for (fit in list(short, long)) expect_equal(region(fit, paste(name, "> 0.05"))$prior_prob_alt, 2 * pnorm(-.05 / sd), tolerance = 1e-5, info = name)
  }

  # SDs of random effects
  short <- converted_tests_fit(~ diag(0 + x | g), prior_heterogeneity = prior_random(sd = half_normal(.35)))
  long  <- converted_tests_fit(~ diag(1 + x | g), prior_heterogeneity = prior_random(g = random_block(terms = list(intercept = zero, x = half_normal(.35)))))
  k <- mean(d$x) / sd(d$x)
  for (fit in list(short, long)) {
    draws <- unclass(as_draws_matrix(fit))
    expect_equal(draws[, "tau(intercept)"], mean(d$x) * draws[, "tau(x)"], ignore_attr = TRUE)
    for (at in c(.1, 1)) expect_equal(region(fit, paste("tau(intercept) >", at))$prior_prob_alt, 2 * pnorm(-at / (k * .35)), tolerance = 1e-6)
    # both are zero in the same models
    expect_equal(hypothesis(fit, "tau(intercept) = 0", density_method = "KDE")$BF, hypothesis(fit, "tau(x) = 0", density_method = "KDE")$BF, tolerance = .01)
  }
})

test_that("converted SDs have the prior of a divided total", {
  skip_on_cran()
  set.seed(1)
  for (random in list(~ us(1 + x | g), list(~ 1 + x | g, ~ 1 | o))) {
    fit <- converted_tests_fit(random, mods = ~ z, prior_mods = prior_R2(), prior_heterogeneity = half_normal(.35))
    a <- .analysis(fit)
    n <- 20000L
    simulated <- as.list.environment(a, all.names = TRUE)
    class(simulated) <- class(a)
    prior <- BayesTools::bt_prior_draws(a$model, n, names(a$priors))$values
    draws <- a$draws[rep(1L, n), , drop = FALSE]
    own <- intersect(colnames(draws), colnames(prior))
    draws[, own] <- prior[, own]
    simulated$draws <- draws
    simulated$events <- a$events[rep(1L, n), , drop = FALSE]
    truth <- .random_quantities(simulated)
    prefix <- if (is.list(random)) "g: " else ""
    for (label in paste0(prefix, c("tau(intercept)", "tau(x)"))) for (at in c(.1, .3)) {
      expect_lt(abs(region(fit, paste0("`", label, "` > ", at))$prior_prob_alt - mean(truth[, label] > at)), 5 * sqrt(.25 / n))
    }
    expect_error(hypothesis(fit, paste0("`", prefix, "tau(intercept)` = 0"), density_method = "KDE"),
                 "only if all of tau[(]intercept[)], tau[(]x[)] are zero.*Compare the models with and without the random effect", class = "RoBMA_density_method_unavailable")
    curve <- prepare_plot(fit, "prior", paste0(prefix, "tau(intercept)"))$payload
    expect_gt(length(curve$curves), 0L)
  }
})

test_that("a stated intercept of one of several scale formulas has no null", {
  positive <- prior("lognormal", list(-1, .5))
  d <- converted_tests_data()
  plan <- function(...) .analysis(suppressMessages(BMA.mv(yi = y, V = se^2, data = d, measure = "SMD", ..., only_priors = TRUE)), allow_prior = TRUE)
  common <- plan(random = ~ 1 | g, scale = ~ x, prior_scale = list(intercept = positive))
  named  <- plan(random = ~ 1 | g, scale = list(g = ~ x), prior_scale = list(g = list(intercept = positive)))
  expect_length(common$nulls[names(common$nulls) == "tau"], 0L)
  root <- named$component_scale$roots[[1L]]$id
  expect_false(root %in% names(named$nulls))
  expect_length(common$nulls, length(named$nulls))
  # the other random effect keeps the default prior and its null
  both <- plan(random = list(g = ~ 1 | g, o = ~ 1 | o), scale = list(g = ~ x, o = ~ z), prior_scale = list(g = list(intercept = positive), o = list()))
  ids <- vapply(both$component_scale$roots, `[[`, "", "id")
  expect_identical(unname(ids %in% names(both$nulls)), c(FALSE, TRUE))
  expect_equal(both$priors[[ids[1L]]]$weight, positive$weight)
  # also if the other one has a stated prior, or no heterogeneity
  two <- function(...) {
    fit <- plan(random = list(g = ~ 1 | g, o = ~ 1 | o), scale = list(g = ~ x, o = ~ z), prior_scale = list(g = list(intercept = positive), o = list()), ...)
    list(nulls = unname(ids %in% names(fit$nulls)), priors = fit$priors[ids])
  }
  stated <- two(prior_heterogeneity = half_normal(.5))
  expect_identical(stated$nulls, c(FALSE, TRUE))
  expect_equal(stated$priors[[2L]]$parameters, half_normal(.5)$parameters)
  for (off in list(NULL, FALSE)) {
    none <- two(prior_heterogeneity = off)
    expect_identical(none$priors[[1L]]$distribution, "lognormal")
    expect_identical(none$priors[[2L]]$distribution, "point")
    expect_identical(none$nulls, c(FALSE, FALSE))
  }
  # a stated null belongs to every random effect
  expect_identical(two(prior_heterogeneity_null = prior("point", list(0)))$nulls, c(TRUE, TRUE))
  # the prior of the correlation or of contrasts is no prior of the SD
  for (own in list(prior_random(cor = prior("uniform", list(-1, 1))), prior_random(cor = prior("uniform", list(-.5, .5))))) {
    slopes <- plan(random = ~ 1 + x | g, scale = list(g = ~ z), prior_scale = list(g = list(intercept = positive)), prior_heterogeneity = own)
    expect_false(slopes$component_scale$roots[[1L]]$id %in% names(slopes$nulls))
  }
  # a point at zero is stated as a null, with one and with several formulas
  spike <- BayesTools::prior_mixture(list(prior("point", list(0), prior_weights = 1), prior("lognormal", list(-1, .5), prior_weights = 3)))
  expect_error(plan(random = ~ 1 | g, scale = ~ x, prior_scale = list(intercept = spike)), "Specify the alternative in 'prior_scale'", class = "RoBMA_input_error")
  expect_error(plan(random = ~ 1 | g, scale = list(g = ~ x), prior_scale = list(g = list(intercept = spike))),
               "Specify the alternative in 'prior_scale'", class = "RoBMA_input_error")
  # a common prior without a random effect that uses it is an error, as with one formula
  for (formula in list(~ x, list(g = ~ x))) {
    own <- list(intercept = positive)
    expect_error(plan(random = ~ 1 | g, scale = formula, prior_scale = if (is.list(formula)) list(g = own) else own, prior_heterogeneity = half_normal(.5)),
                 class = "RoBMA_prior_intercept_conflict")
  }
})

test_that("summaries and diagnostics list every SD that has its own value", {
  skip_on_cran()
  # id() has one SD for standardized predictors, and two in original units
  fit <- converted_tests_fit(~ id(1 + x | g))
  labels <- function(...) as.data.frame(summary(fit, ...))$parameter
  expect_true(all(c("tau(intercept)", "tau(x)") %in% labels()))
  expect_true("tau" %in% labels(standardized_coefficients = TRUE) && !"tau(x)" %in% labels(standardized_coefficients = TRUE))
  expect_true(all(c("tau(intercept)", "tau(x)") %in% names(coef(fit))))
  expect_true(all(c("tau(intercept)", "tau(x)") %in% colnames(as_draws_matrix(fit))))

  # a note explains a random effect that the formula does not have
  slope <- converted_tests_fit(~ us(0 + x | g))
  text <- paste(capture.output(print(summary(slope))), collapse = " ")
  expect_match(text, "leaves? out", perl = TRUE)
  expect_no_match(paste(capture.output(print(summary(slope, standardized_coefficients = TRUE))), collapse = " "), "leaves? out", perl = TRUE)

  # influence on SDs with their own priors
  split <- suppressWarnings(add_loo(converted_tests_fit(~ us(1 + f * x | g), prior_heterogeneity = prior_random(sd = half_normal(.35)), set_contrast_factor_predictors = "meandif")))
  effects <- suppressWarnings(dfbetas(split, type = "scale"))
  raw <- suppressWarnings(dfbetas(split, type = "scale", coefficient_coding = "raw"))
  expect_true("tau(f{1})" %in% names(raw) && !any(grepl("{", names(effects), fixed = TRUE)))
  draws <- unclass(as_draws_matrix(split, coefficient_coding = "raw"))
  expect_true(all(names(raw) %in% colnames(draws)))
  separate <- suppressWarnings(add_loo(converted_tests_fit(list(g = ~ 1 | g, o = ~ 1 | o), scale = list(g = ~ x, o = ~ z))))
  ratio <- suppressWarnings(covratio(separate, type = "scale"))
  expect_length(ratio, 36L)
  expect_true(all(is.finite(ratio)))
})

test_that("draws and plots of averaged scale formulas follow the heterogeneity", {
  skip_on_cran()
  fit <- converted_tests_fit(list(g = ~ 1 | g, o = ~ 1 | o), model = BMA.mv, scale = list(g = ~ x, o = ~ z), sample = 400L)
  a <- .analysis(fit)
  draws <- unclass(as_draws_matrix(fit))
  d <- converted_tests_data()
  for (root in a$component_scale$roots) {
    name <- root$design$ids[1L]
    expect_true(name %in% colnames(draws))
    on <- a$draws[, root$id] > 0
    expect_true(any(!on))
    expect_identical(unname(is.na(draws[, name])), unname(!on))
    predictor <- root$design$terms[2L]
    expect_equal(draws[on, name], log(a$draws[on, root$id]) - mean(d[[predictor]]) / sd(d[[predictor]]) * a$draws[on, root$ids], ignore_attr = TRUE)
  }

  # the prefix of a coefficient name chooses the formula of its prior
  both <- suppressMessages(suppressWarnings(brma(yi = y, sei = se, data = d, mods = ~ f, scale = ~ f, measure = "SMD", set_contrast_factor_predictors = "meandif",
    prior_mods = prior_factor("mnormal", list(0, .5), contrast = "meandif"), prior_scale = prior_factor("mnormal", list(0, .2), contrast = "meandif"), only_priors = TRUE)))
  height <- function(name) max(prepare_plot(both, "prior", name)$payload$curves$y)
  expect_equal(height("log_tau_f[dif: a]") / height("mu_f[dif: a]"), 2.5, tolerance = .01)

  # the state of an allocation does not count without heterogeneity
  cluster <- suppressMessages(suppressWarnings(BMA(yi = y, sei = se, data = d, cluster = g, measure = "SMD", prior_heterogeneity_allocation_null = prior("point", list(.5)),
    chains = 1L, sample = 400L, burnin = 100L, adapt = 300L, seed = 5L, silent = TRUE, convergence_checks = NULL)))
  payload <- prepare_plot(cluster, "models", component_view = c(rho = "individual"))$payload
  members <- grep("^rho", colnames(payload$events), value = TRUE)
  tau <- payload$events[, "tau"]
  expect_gt(length(members), 1L)
  expect_true(any(!tau) && any(tau))
  expect_false(any(payload$events[!tau, members]))
  expect_true(all(rowSums(payload$events[tau, members[members != "rho"], drop = FALSE]) == 1L))
})
